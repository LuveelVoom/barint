// Distinct solutions (barint). Merges results that are the same reaction;
// the full list is unchanged. Included by Barrister.cpp after TrimSolutions.
//   1. Pieces of the stable part (8-connected at distance <= 2, so pieces are
//      >= 2 dead cells apart and stable on their own) whose removal leaves the
//      evolution unchanged until recovery + min-stable-interval are dropped.
//   2. Results equal after a shift along the starting object's path by whole
//      periods, or after a symmetry of the rule mapping the starting object to
//      one of its own phases (moving the same way), are merged.
//   3. (distinct-by-reaction) Results whose reactions are equal under the same
//      maps are merged, whatever the catalyst: the reaction is the sequence of
//      cells differing from the catalyst (world XOR catalyst) from the first
//      generation it differs from the unperturbed object to recovery +
//      min-stable-interval. The smallest catalyst is kept.
// Only COMPLETED results take part; the others are kept as they are, unless the
// caller asks for pins (Pinned.inc): then they are pinned first and take part too.
// Coordinates: x = column, y = bit, both taken into [-32, 32).

#include "Pinned.inc"

typedef std::vector<std::pair<int, int>> CellList;

static CellList CentredCells(const LifeState &s) {
  CellList out;
  for (auto [x, y] : s.OnCells())
    out.push_back({x >= 32 ? x - 64 : x, y >= 32 ? y - 64 : y});
  std::sort(out.begin(), out.end());
  return out;
}
static LifeState StateOf(const CellList &cells) {
  LifeState s;
  for (auto [x, y] : cells)
    s.Set((x + 64) & 63, (y + 64) & 63);
  return s;
}
static std::pair<int, int> TransformCell(int t, int x, int y) {
  switch (t) {
  case 0: return {x, y};   case 1: return {-x, y};  case 2: return {x, -y};  case 3: return {-x, -y};
  case 4: return {y, x};   case 5: return {-y, x};  case 6: return {y, -x};  default: return {-y, -x};
  }
}
// Shape up to translation: cells moved so the bounding box starts at (0, 0).
static std::pair<CellList, std::pair<int, int>> Normalised(CellList c) {
  int mx = INT32_MAX, my = INT32_MAX;
  for (auto [x, y] : c) { mx = std::min(mx, x); my = std::min(my, y); }
  for (auto &p : c) { p.first -= mx; p.second -= my; }
  std::sort(c.begin(), c.end());
  return {c, {mx, my}};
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

struct DistinctInfo {
  bool moving = false;            // starting object is a spaceship
  unsigned period = 0;            // 0: no period found (no shifts, no phase-shifted mirrors)
  std::pair<int, int> d{0, 0};    // displacement per period
  std::vector<std::pair<int, std::pair<int, int>>> maps;  // (transform, offset), identity first
  std::string summary;
};

static DistinctInfo AnalyseStart(const SearchParams &params) {
  DistinctInfo info;
  info.maps.push_back({0, {0, 0}});
  LifeState startingActive = params.startingState.state & ~params.stable.state;
  LifeState startingStableOff = params.stable.state & ~params.startingState.state;
  if (startingActive.IsEmpty() || !startingStableOff.IsEmpty()) {
    info.summary = "no shifts or symmetries (start has no active cells, or stable cells that start OFF)";
    return info;
  }
  std::vector<CellList> phases{CentredCells(startingActive)};
  LifeState s = startingActive;
  auto n0 = Normalised(phases[0]);
  for (unsigned g = 1; g <= 256; g++) {
    s.Step();
    CellList c = CentredCells(s);
    if (c.empty()) break;
    auto n = Normalised(c);
    if (n.first == n0.first) {
      info.period = g;
      info.d = {n.second.first - n0.second.first, n.second.second - n0.second.second};
      info.moving = info.d != std::make_pair(0, 0);
      break;
    }
    phases.push_back(c);
  }
  if (!info.period) {
    info.summary = "starting object has no period <= 256: no shifts or symmetries";
    return info;
  }
  for (int t = 1; t < 8; t++) {
    if (!RuleHasSymmetry(t) || TransformCell(t, info.d.first, info.d.second) != info.d)
      continue;
    CellList tc;
    for (auto [x, y] : phases[0]) tc.push_back(TransformCell(t, x, y));
    auto nt = Normalised(tc);
    for (unsigned j = 0; j < info.period; j++) {
      auto nj = Normalised(phases[j]);
      if (nj.first == nt.first) {
        info.maps.push_back({t, {nj.second.first - nt.second.first, nj.second.second - nt.second.second}});
        break;
      }
    }
  }
  std::ostringstream o;
  o << "starting object: period " << info.period;
  if (info.moving) o << ", moves (" << info.d.first << "," << info.d.second << ")";
  o << ", " << info.maps.size() - 1 << " symmetr" << (info.maps.size() == 2 ? "y" : "ies") << " used";
  info.summary = o.str();
  return info;
}

// The stable part with inert pieces removed (pinned OFF cells belong to the pieces;
// pins of removed pieces are dropped from `pins`).
static CellList NeededPart(const LifeState &world, const LifeState &active, unsigned T, Pins &pins) {
  CellList rest = CentredCells((world & ~active) | pins.off);
  std::vector<CellList> pieces;
  std::vector<bool> used(rest.size(), false);
  for (size_t i = 0; i < rest.size(); i++) {
    if (used[i]) continue;
    CellList piece{rest[i]};
    used[i] = true;
    for (size_t k = 0; k < piece.size(); k++)
      for (size_t m = 0; m < rest.size(); m++)
        if (!used[m] && std::abs(rest[m].first - piece[k].first) <= 2 && std::abs(rest[m].second - piece[k].second) <= 2) {
          used[m] = true;
          piece.push_back(rest[m]);
        }
    pieces.push_back(piece);
  }
  std::vector<LifeState> full{world};
  for (unsigned g = 0; g < T; g++) { full.push_back(full.back()); full.back().Step(); pins.Apply(full.back()); }
  const Pins all = pins;
  CellList needed;
  for (auto &piece : pieces) {
    LifeState p = StateOf(piece);
    LifeState w = world & ~p, on = p & ~all.off;
    Pins others{all.on & ~p, all.off & ~p};
    bool inert = true;
    for (unsigned g = 1; g <= T && inert; g++) {
      w.Step();
      others.Apply(w);
      inert = (w | on) == full[g];
    }
    if (!inert) {
      for (auto &c : CentredCells(on)) needed.push_back(c);
    } else {
      pins.on &= ~p;
      pins.off &= ~p;
    }
  }
  std::sort(needed.begin(), needed.end());
  return needed;
}

// A list of cell sets up to the maps (all moved together).
static std::vector<CellList> CanonicalKey(const std::vector<CellList> &frames, const DistinctInfo &info) {
  std::vector<CellList> best;
  bool first = true;
  for (auto &[t, off] : info.maps) {
    std::vector<CellList> c = frames;
    long mn = LONG_MAX;
    long dd = (long)info.d.first * info.d.first + (long)info.d.second * info.d.second;
    for (auto &fr : c)
      for (auto &p : fr) {
        auto [tx, ty] = TransformCell(t, p.first, p.second);
        p = {tx + off.first, ty + off.second};
        mn = std::min(mn, (long)p.first * info.d.first + (long)p.second * info.d.second);
      }
    if (info.moving && mn != LONG_MAX) {   // shift by whole periods, smallest projection into [0, |d|^2)
      long k = -(long)std::floor((double)mn / dd);
      for (auto &fr : c)
        for (auto &p : fr) { p.first += k * info.d.first; p.second += k * info.d.second; }
    }
    for (auto &fr : c) std::sort(fr.begin(), fr.end());
    if (first || c < best) { best = std::move(c); first = false; }
  }
  return best;
}

// Reaction up to the maps: frames (world XOR catalyst) from the first
// generation that differs from the unperturbed object to T.
static std::vector<CellList> ReactionKey(const LifeState &world, const LifeState &cat, const LifeState &active,
                                         unsigned T, const Pins &pins, const DistinctInfo &info) {
  std::vector<CellList> frames;
  LifeState w = world, o = active;
  bool started = false;
  for (unsigned g = 0; g <= T; g++) {
    LifeState f = w ^ cat;
    if (!started && !(f == o)) started = true;
    if (started) frames.push_back(CentredCells(f));
    w.Step(); pins.Apply(w); o.Step();
  }
  return CanonicalKey(frames, info);
}

// With outPins, results that aren't still lifes are pinned (Pinned.inc) and take
// part; *outPins gets the pins of each returned result.
std::vector<Solution> DistinctSolutions(const SearchParams &params, const std::vector<Solution> &solutions, std::string &summary,
                                        std::vector<Pins> *outPins = nullptr) {
  DistinctInfo info = AnalyseStart(params);
  const bool debug = getenv("DISTINCTDBG") && !outPins;
  LifeState active = params.startingState.state & ~params.stable.state;
  std::map<std::vector<CellList>, size_t> seen;
  if (debug) {
    fprintf(stderr, "DRULE %s\nDACTIVE", gIntRule.name.c_str());
    for (auto [x, y] : CentredCells(active)) fprintf(stderr, " %d,%d", x, y);
    fprintf(stderr, "\n");
  }
  std::vector<Solution> out;
  std::vector<Pins> pinsOf;      // parallel to out
  std::vector<bool> takesPart;   // parallel to out
  size_t inertDropped = 0, pinnedResults = 0, unpinnable = 0;
  auto better = [&](const Solution &a, const Pins &pa, const Solution &b, const Pins &pb) {
    if (pa.Count() != pb.Count()) return pa.Count() < pb.Count();
    return (a.state & ~active).GetPop() < (b.state & ~active).GetPop();
  };
  for (auto &original : solutions) {
    Solution s = original;
    Pins pins;
    bool ok = s.completionResult == CompletionResult::COMPLETED;
    if (outPins) {
      ok = IsStillLife(StableBackground(s));
      if (!ok) {
        ok = PinSolution(params, s, pins);
        ok ? pinnedResults++ : unpinnable++;
      }
    }
    if (!ok) { out.push_back(s); pinsOf.push_back({}); takesPart.push_back(false); continue; }
    unsigned T = s.recoveryGen + params.minStableInterval;
    CellList needed = NeededPart(s.state, active, T, pins);
    if (needed.size() < CentredCells(s.state & ~active).size()) inertDropped++;
    if (debug) {   // where the dropped cells came from
      LifeState dropped = (s.state & ~active) & ~StateOf(needed);
      fprintf(stderr, "DINERT %zu search %u completion %u\n", (size_t)(&original - &solutions[0]),
              (dropped & s.stable.state).GetPop(), (dropped & s.completed & ~s.stable.state).GetPop());
    }
    auto key = CanonicalKey({needed, CentredCells(pins.on), CentredCells(pins.off)}, info);
    Solution r = s;
    r.state = StateOf(needed) | active;
    if (debug) {
      auto f = seen.find(key);
      fprintf(stderr, "DCLASS %zu %zu", &original - &solutions[0], f == seen.end() ? out.size() : f->second);
      for (auto [x, y] : needed) fprintf(stderr, " %d,%d", x, y);
      fprintf(stderr, "\n");
    }
    auto it = seen.find(key);
    if (it == seen.end()) {
      seen[key] = out.size();
      out.push_back(r);
      pinsOf.push_back(pins);
      takesPart.push_back(true);
    } else if (better(r, pins, out[it->second], pinsOf[it->second])) {
      out[it->second] = r;   // keep the smallest
      pinsOf[it->second] = pins;
    }
  }
  size_t afterShape = out.size(), reactionMerged = 0;
  if (params.distinctByReaction) {
    std::vector<Solution> out2;
    std::vector<Pins> pinsOf2;
    std::map<std::vector<CellList>, size_t> seenR;
    for (size_t i = 0; i < out.size(); i++) {
      const Solution &r = out[i];
      const Pins &pins = pinsOf[i];
      if (!takesPart[i]) { out2.push_back(r); pinsOf2.push_back(pins); continue; }
      LifeState cat = r.state & ~active;
      unsigned T = r.recoveryGen + params.minStableInterval;
      auto key = ReactionKey(r.state, cat, active, T, pins, info);
      auto it = seenR.find(key);
      size_t cls = it == seenR.end() ? out2.size() : it->second;
      if (debug) {
        fprintf(stderr, "DREACT %zu", cls);
        for (auto [x, y] : CentredCells(cat)) fprintf(stderr, " %d,%d", x, y);
        fprintf(stderr, " T%u\n", T);
      }
      if (it == seenR.end()) {
        seenR[key] = out2.size();
        out2.push_back(r);
        pinsOf2.push_back(pins);
      } else {
        reactionMerged++;
        if (better(r, pins, out2[cls], pinsOf2[cls])) {
          out2[cls] = r;   // keep the smallest catalyst (a real still life before a pinned one)
          pinsOf2[cls] = pins;
        }
      }
    }
    out = std::move(out2);
    pinsOf = std::move(pinsOf2);
  }
  std::ostringstream o;
  o << out.size() << " distinct of " << solutions.size() << " (" << inertDropped
    << " had pieces that never matter";
  if (params.distinctByReaction)
    o << ", " << reactionMerged << " of " << afterShape << " merged as the same reaction with another catalyst";
  o << "; " << info.summary << ")";
  if (outPins) {
    size_t left = 0;
    for (auto &p : pinsOf) left += p.Count() > 0;
    o << "; " << pinnedResults << " results without a still-life completion pinned, " << left << " left after merging";
    if (unpinnable) o << ", " << unpinnable << " could not be pinned (kept as they are)";
    *outPins = pinsOf;
  }
  summary = o.str();
  return out;
}
