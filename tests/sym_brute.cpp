// Independent check for symmetric searches (tests/sym_check.py): enumerates every
// orbit-symmetric still life in the free cells, simulates it and prints the ones
// that recover. Only the rule tables (IntRule.hpp) are shared with barint.
// stdin: rule; maxFirst maxWindow minStable maxActive; nActive, cells; nOrbits, then per orbit n, cells
#include <cstdio>
#include <iostream>
#include "../IntRule.hpp"
typedef std::vector<std::pair<int,int>> Cells;
typedef std::vector<uint64_t> Grid;   // 64 columns, bit = y, torus
static Grid step(const Grid &g) {
  Grid r(64);
  for (int x = 0; x < 64; x++) {
    uint64_t L = g[(x+63)&63], C = g[x], R = g[(x+1)&63], any = L|C|R;
    any |= any<<1 | any>>63; any |= any>>1 | any<<63;
    r[x] = IntStepBits(L, C, R, any);
  }
  return r;
}
static Grid zoi(const Grid &g) {
  Grid r(64);
  for (int x = 0; x < 64; x++) { uint64_t c = g[(x+63)&63]|g[x]|g[(x+1)&63]; r[x] = c | c<<1 | c>>63 | c>>1 | c<<63; }
  return r;
}
static Cells readCells() { int n; std::cin >> n; Cells c(n); for (auto &p : c) std::cin >> p.first >> p.second; return c; }
int main() {
  std::string rule, err; int maxFirst, maxWindow, minStable, maxActive, k;
  std::cin >> rule >> maxFirst >> maxWindow >> minStable >> maxActive;
  if (!IntRuleSetup(rule, err)) { std::cerr << err; return 1; }
  Cells active = readCells(); std::cin >> k;
  std::vector<Cells> orb(k); for (auto &o : orb) o = readCells();
  Cells check;   // windows that can be affected
  { Grid g(64); for (auto &o : orb) for (auto [x,y] : o) g[x] |= 1ull<<y; g = zoi(g);
    for (int x = 0; x < 64; x++) for (int y = 0; y < 64; y++) if (g[x]>>y&1) check.push_back({x,y}); }
  Grid s(64);
  for (uint64_t i = 1; i < 1ull<<k; i++) {       // Gray code
    for (auto [x,y] : orb[__builtin_ctzll(i)]) s[x] ^= 1ull<<y;
    bool still = true;
    for (auto [x,y] : check)
      if (gIntRule.next[IntIndex9(s[(x+63)&63], s[x], s[(x+1)&63], y)] != (s[x]>>y&1)) { still = false; break; }
    if (!still) continue;
    Grid w = s, z = zoi(s);
    for (auto [x,y] : active) w[x] |= 1ull<<y;
    bool inter = false, ok = false; int start = 0, rec = 0, after = 0;
    for (int g = 1; g < 1000; g++) {
      w = step(w);
      int n = 0; for (int x = 0; x < 64; x++) n += __builtin_popcountll((w[x]^s[x]) & z[x]);
      if (ok) { if (n || ++after == 7) break; continue; }
      if (maxActive >= 0 && n > maxActive) break;
      if (n && !inter) { inter = true; start = g-1; }
      if (!inter) { if (g >= maxFirst) break; continue; }
      if (n) rec = 0; else if (++rec == minStable) { ok = true; continue; }
      if (g > start + maxWindow) break;
    }
    if (!ok) continue;
    printf("%d", after == 7);    // 1: no second hit within 7 generations
    for (int x = 0; x < 64; x++) for (int y = 0; y < 64; y++) if (s[x]>>y&1) printf(" %d,%d", x, y);
    printf("\n");
  }
}
