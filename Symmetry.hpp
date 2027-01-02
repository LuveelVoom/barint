#pragma once
// Symmetric searches (barint, `symmetry`). Starting pattern, unknown region and
// catalyst are invariant under a group of maps p -> T(p) + offset (mod 64), and
// the rule table is invariant under each T, so every generation is too. The
// search then only ever sets whole orbits of catalyst cells (LifeStableState::
// SetOn / SetOff), and the 3x3 tables used near an axis or centre skip windows
// whose tied cells differ.
// Coordinates: x = column, y = bit, y down, as in IntRule.hpp.

#include <algorithm>
#include <array>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "IntRule.hpp"
#include "LifeAPI.h"

static std::pair<int, int> TransformCell(int t, int x, int y) {
  switch (t) {
  case 0: return {x, y};   case 1: return {-x, y};  case 2: return {x, -y};  case 3: return {-x, -y};
  case 4: return {y, x};   case 5: return {-y, x};  case 6: return {y, -x};  default: return {-y, -x};
  }
}
// Is transform t a symmetry of the rule table? (index bits as in IntIndex9)
static bool RuleHasSymmetry(int t) {
  static const int ox[8] = {1, 0, -1, 1, -1, 1, 0, -1}, oy[8] = {1, 1, 1, 0, 0, -1, -1, -1};
  // bit b (0..7) is the neighbour at (ox[b], oy[b]); bit 8 the centre
  int perm[8];
  for (int b = 0; b < 8; b++) {
    auto [tx, ty] = TransformCell(t, ox[b], oy[b]);
    for (int c = 0; c < 8; c++)
      if (ox[c] == tx && oy[c] == ty) perm[b] = c;
  }
  for (unsigned idx = 0; idx < 512; idx++) {
    unsigned tidx = idx & 256;
    for (int b = 0; b < 8; b++)
      if (idx & (1u << b)) tidx |= 1u << perm[b];
    if (gIntRule.next[idx] != gIntRule.next[tidx])
      return false;
  }
  return true;
}

struct SearchSymmetry {
  // Which positions of a 3x3 lie in the same orbit.
  struct Ties {
    std::array<bool, 512> ok;       // do tied positions agree in this 9-bit window?
    std::vector<uint32_t> still;    // as IntRule::still, over agreeing windows only
  };

  bool on = false;
  std::vector<std::pair<int, std::pair<int, int>>> maps;  // (transform, offset), identity first
  std::vector<std::vector<std::pair<int, int>>> orbit;    // of cell x * 64 + y, the cell itself first
  LifeState largerOrbit[8];                               // cells whose orbit has more than k cells
  std::vector<Ties> ties;                                 // 0: no ties
  std::array<uint8_t, 64 * 64> tiesAt;

  const std::vector<std::pair<int, int>> &Orbit(std::pair<int, int> c) const { return orbit[c.first * 64 + c.second]; }
  const Ties &TiesAt(unsigned x, unsigned y) const { return ties[tiesAt[x * 64 + y]]; }

  static std::vector<int> Group(const std::string &name) {
    static const std::map<std::string, std::vector<int>> groups = {
        {"C1", {0}},          {"D2|", {0, 1}},       {"D2-", {0, 2}},       {"D2\\", {0, 4}},
        {"D2/", {0, 7}},      {"C2", {0, 3}},        {"C4", {0, 3, 5, 6}},  {"D4+", {0, 1, 2, 3}},
        {"D4x", {0, 3, 4, 7}}, {"D8", {0, 1, 2, 3, 4, 5, 6, 7}}};
    auto it = groups.find(name);
    return it == groups.end() ? std::vector<int>{} : it->second;
  }

  // (cx2, cy2): twice the centre. Returns an error text, empty if fine.
  std::string Setup(const std::string &name, int cx2, int cy2) {
    maps.clear();
    auto group = Group(name);
    if (group.empty())
      return "unknown symmetry '" + name + "' (C1, C2, C4, D2|, D2-, D2\\, D2/, D4+, D4x, D8)";
    for (int t : group) {
      if (!RuleHasSymmetry(t))
        return "the rule does not have the symmetry " + name;
      auto [tx, ty] = TransformCell(t, cx2, cy2);
      if ((cx2 - tx) % 2 || (cy2 - ty) % 2)
        return name + " needs a centre with both coordinates whole or both half";
      maps.push_back({t, {(cx2 - tx) / 2, (cy2 - ty) / 2}});
    }
    on = maps.size() > 1;
    if (!on)
      return "";

    orbit.assign(64 * 64, {});
    for (auto &l : largerOrbit) l = LifeState();
    for (int x = 0; x < 64; x++)
      for (int y = 0; y < 64; y++) {
        auto &o = orbit[x * 64 + y];
        for (auto &[t, off] : maps) {
          auto [tx, ty] = TransformCell(t, x, y);
          std::pair<int, int> p = {(tx + off.first) & 63, (ty + off.second) & 63};
          if (std::find(o.begin(), o.end(), p) == o.end()) o.push_back(p);
        }
        for (unsigned k = 0; k < o.size(); k++) largerOrbit[k].Set(x, y);
      }

    static const int dx[9] = {1, 0, -1, 1, -1, 1, 0, -1, 0}, dy[9] = {1, 1, 1, 0, 0, -1, -1, -1, 0};
    std::map<std::array<int, 9>, uint8_t> classes;
    ties.clear();
    auto classOf = [&](const std::array<int, 9> &rep) -> uint8_t {   // rep[b]: first position tied to b
      auto [it, isNew] = classes.insert({rep, (uint8_t)ties.size()});
      if (isNew) ties.push_back(MakeTies(rep));
      return it->second;
    };
    classOf({0, 1, 2, 3, 4, 5, 6, 7, 8});
    for (int x = 0; x < 64; x++)
      for (int y = 0; y < 64; y++) {
        std::array<int, 9> rep;
        for (int b = 0; b < 9; b++) {
          rep[b] = b;
          auto &o = Orbit({(x + dx[b]) & 63, (y + dy[b]) & 63});
          for (int c = b - 1; c >= 0; c--)
            if (std::find(o.begin(), o.end(), std::make_pair((x + dx[c]) & 63, (y + dy[c]) & 63)) != o.end()) rep[b] = c;
        }
        tiesAt[x * 64 + y] = classOf(rep);
      }
    return "";
  }

private:
  static Ties MakeTies(const std::array<int, 9> &rep) {
    Ties r;
    for (unsigned w = 0; w < 512; w++) {
      r.ok[w] = true;
      for (int b = 0; b < 9; b++)
        if ((w >> b & 1) != (w >> rep[b] & 1)) r.ok[w] = false;
    }
    r.still.assign(1u << 18, 0);
    for (unsigned unk = 0; unk < 512; unk++)
      for (unsigned onCells = 0; onCells < 512; onCells++) {
        if (onCells & unk) continue;
        unsigned andMask = 511, orMask = 0, sub = 0;
        bool any = false;
        while (true) {
          unsigned w = onCells | sub;
          if (r.ok[w] && gIntRule.next[w] == (w >> 8 & 1)) { any = true; andMask &= w; orMask |= w; }
          if (sub == unk) break;
          sub = (sub - unk) & unk;
        }
        if (any)
          r.still[(unk << 9) | onCells] = (1u << 31) | (andMask & unk) | ((~orMask & unk & 511u) << 9);
      }
    return r;
  }
};

inline SearchSymmetry gSym;
