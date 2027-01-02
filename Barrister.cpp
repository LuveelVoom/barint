#include <cassert>
#include <cmath>
#include <stack>
#include <map>
#include <set>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <csignal>
#include <atomic>
#include <mutex>
#include <thread>
#include <pthread.h>
#include <functional>
#include <optional>
#include <deque>
#include <sstream>
#include <climits>

#include "toml/toml.hpp"

#include "Bits.hpp"
#include "LifeAPI.h"
#include "LifeStableState.hpp"
#include "LifeUnknownState.hpp"
#include "RotorDescription.hpp"
#include "Params.hpp"
#include "Parsing.hpp"

// Idea:
//
// * Calculate the frontier

// * Go through it a single cell at a time

// * For each cell, determine which of the cases (ON to OFF, OFF to
// ON, STABLE to STABLE) are allowed. If there is only one then set it
// and remove the cell from the frontier

// * If we set any cell of the frontier, then propagate stable and
// start over

// * Once there are only true choices left, branch on a cell in the
// frontier (earliest first?)

// After branching, we will likely get some new frontier cells, and
// some previous frontier cells might become settable. Maybe we should
// check the existing frontier cells for any settable ones quickly,
// before doing a full recalculation. (Maybe only if we have made the
// new cell active instead of stable)

// It might also be useful to calculate the "semi-frontier" while
// calculating the frontier, and using that information somehow when
// choosing which cell to branch on. Perhaps something like: branch on
// the frontier cell whose ZOI (over all generations) touches the most
// semi-frontier cells

// The UnknownStep could be made more intelligent by handling unknown
// active cells in the neighbourhood. E.g., if we are a DEAD6 cell
// then we will stay dead.

// It may not be worth the cost: if there is an unknown active cell
// then the current cell is likely to be swamped in the next
// generation or two

const unsigned maxFrontierGens = 6;
const unsigned maxBranchFastCount = 1;
const unsigned maxCalculateRounds = 1;

const unsigned maxCellActiveWindowGens = 0;
const unsigned maxCellActiveStreakGens = 0;

struct Solution {
  LifeState state;
  LifeState completed;
  LifeStableState stable;
  LifeStableState interactionStable;
  LifeState stator;

  unsigned interactionGen;
  unsigned recoveryGen;

  CompletionResult completionResult;

  bool operator==(const Solution&) const = default; // I don't really know why I need to say this

  // Doesn't have to be fast
  auto operator<=>(const Solution &other) const {
    if (auto c = interactionGen <=> other.interactionGen; c != 0) return c;
    if (auto c = stable.state.GetPop() <=> other.stable.state.GetPop(); c != 0) return c;
    if (auto c = recoveryGen <=> other.recoveryGen; c != 0) return c;
    return stable.state.GetHash() <=> other.stable.state.GetHash();
  }
};

Transition AllowedTransitions(bool state, bool unknownstable, bool stablestate,
                              bool forcedInactive, bool forcedUnchanging, bool inzoi, Transition unperturbed) {
  auto result = Transition::ANY & ~Transition::STABLE_TO_STABLE;

  // If current state is known, remove options with the wrong previous state
  if (!unknownstable && state)
    result &= Transition::ON_TO_OFF | Transition::ON_TO_ON;
  if (!unknownstable && !state)
    result &= Transition::OFF_TO_OFF | Transition::OFF_TO_ON;

  if (forcedInactive && inzoi) {
    if (unknownstable)
      result &= ~(Transition::OFF_TO_ON | Transition::ON_TO_OFF);
    if (!unknownstable && stablestate)
      result &= ~(Transition::OFF_TO_OFF | Transition::ON_TO_OFF);
    if (!unknownstable && !stablestate)
      result &= ~(Transition::OFF_TO_ON | Transition::ON_TO_ON);
  }

  if (forcedInactive && !inzoi) {
    result &= unperturbed | Transition::OFF_TO_OFF | Transition::ON_TO_ON;
  }

  if (forcedUnchanging && inzoi)
    result &= Transition::OFF_TO_OFF | Transition::ON_TO_ON;

  return result;
}

struct FrontierGeneration {
  LifeUnknownState state;
  LifeUnknownState next;
  LifeState frontierCells;
  LifeState active;
  LifeState changes;
  LifeState forcedInactive;
  LifeState forcedUnchanging;
  unsigned gen;

  void SetTransition(std::pair<int, int> cell, Transition transition) {
    state.SetTransitionPrev(cell, transition);
    next.SetTransitionResult(cell, transition);
  }

  std::string RLE() const {
    LifeHistoryState history(next.state, next.unknown & ~next.unknownStable,
                             next.unknownStable, LifeState());
    return history.RLEWHeader();
  }

  Transition AllowedTransitions(const LifeStableState &stable,
                              std::pair<int, int> cell) const {
    auto allowedTransitions = ::AllowedTransitions(
        state.state.Get(cell), stable.unknown.Get(cell), stable.state.Get(cell),
        forcedInactive.Get(cell), forcedUnchanging.Get(cell),
        stable.dead0.Get(cell), state.UnperturbedTransitionFor(cell));

    return allowedTransitions;
  }
};

class SearchState {
public:
  LifeStableState stable;
  FrontierGeneration frontier;

  LifeState everActive;

  // max-active-trail: what earlier generations add to the trail of the generation
  // after the frontier state, and of the generation being looked at.
  unsigned trailCarry = 0, lookaheadCarry = 0;

  LifeCountdown<maxCellActiveWindowGens> activeTimer;
  LifeCountdown<maxCellActiveStreakGens> streakTimer;

  LifeStableState lastTest;

  unsigned timeSincePropagate;

  unsigned currentGen;

  bool hasInteracted;
  unsigned interactionStart;
  unsigned recoveredTime;

  // Share of the search tree below this node (1 at the root, halved at each
  // branch), for the progress estimate.
  double weight = 1.0;
  unsigned depth = 0;   // number of branches above this node

  SearchParams *params;
  std::vector<Solution> *allSolutions;
  std::set<std::string> *seenRotors;
  LifeStableState *stableAtInteraction;

  SearchState(SearchParams &inparams, std::vector<Solution> &outsolutions, std::set<std::string> &outrotors, LifeStableState &stableAtInteraction);
  SearchState(const SearchState &) = default;
  SearchState &operator=(const SearchState &) = default;

  LifeState ForcedInactiveCells(
      const FrontierGeneration &gen, const LifeState &everActive,
      const LifeCountdown<maxCellActiveWindowGens> &activeTimer,
      const LifeCountdown<maxCellActiveStreakGens> &streakTimer) const;


  LifeState ForcedUnchangingCells(
      const FrontierGeneration &gen, const LifeState &everActive,
      const LifeCountdown<maxCellActiveWindowGens> &activeTimer,
      const LifeCountdown<maxCellActiveStreakGens> &streakTimer) const;


  bool UpdateActive(FrontierGeneration &generation,
                    LifeCountdown<maxCellActiveWindowGens> &activeTimer,
                    LifeCountdown<maxCellActiveStreakGens> &streakTimer);
  std::pair<bool, bool> SetForced(FrontierGeneration &generation);

  std::pair<bool, bool> TestActive(FrontierGeneration &generation);

  std::tuple<bool, bool> PopulateFrontier();
  bool UpdateFrontierStrip(unsigned column);
  bool CalculateFrontier();
  bool RefineFrontier();
  std::pair<bool, bool> TryAdvance();

  // INT port: count-based OptionsFor removed (SetForced is generic now)

  std::pair<unsigned, std::pair<int, int>> ChooseBranchCell() const;

  void SearchStep();

  void RecordOscillator();

  void RecordSolution();
  void PrintSolution(const Solution &solution);

  void SanityCheck();
};

// 2x2 windows containing at least one cell of `a`, each marked at its NW cell.
static LifeState Footprint(LifeState a) {
  LifeState h = a | a.Moved(-1, 0);
  return h | h.Moved(0, -1);
}

// Cells that would raise the footprint `f` by more than `room` windows if active.
static LifeState FootprintForced(LifeState f, unsigned room) {
  if (room >= 4)
    return LifeState();
  // the four windows containing a cell have NW cells at offsets 0/-1, 0/-1
  LifeState a = f, b = f.Moved(1, 0), c = f.Moved(0, 1), d = f.Moved(1, 1);
  LifeState all = a & b & c & d;
  LifeState three = (a & b & (c | d)) | (c & d & (a | b));
  LifeState two = (a & b) | (c & d) | ((a | b) & (c | d));
  LifeState one = a | b | c | d;
  switch (room) {
  case 0: return ~all;
  case 1: return ~three;
  case 2: return ~two;
  default: return ~one;
  }
}

// max-active-trail: trail(g) = windows(g) + floor(3/4 trail(g-1)), where windows
// counts the 2x3 and 3x2 windows containing at least one active cell.
struct TrailWindows {
  LifeState wide, tall; // touched 3x2 / 2x3 windows, each marked at its NW cell

  explicit TrailWindows(LifeState a) {
    LifeState h = a | a.Moved(-1, 0);
    LifeState v = h | h.Moved(0, -1); // 2x2
    wide = v | v.Moved(-1, 0);
    tall = v | v.Moved(0, -1);
  }

  unsigned Count() const { return wide.GetPop() + tall.GetPop(); }

  // Cells that would add more than `room` windows if active.
  LifeState Forced(unsigned room) const {
    if (room >= 12)
      return LifeState();
    LifeState count[4]; // bit-sliced number of untouched windows around each cell
    auto add = [&](LifeState touched, int w, int h) {
      for (int x = 0; x < w; x++)
        for (int y = 0; y < h; y++) {
          LifeState carry = ~touched.Moved(x, y);
          for (auto &c : count) {
            LifeState next = c & carry;
            c = c ^ carry;
            carry = next;
          }
        }
    };
    add(wide, 3, 2);
    add(tall, 2, 3);
    LifeState more, equal = ~LifeState();
    for (int k = 3; k >= 0; k--) {
      if (room >> k & 1) {
        equal &= count[k];
      } else {
        more |= equal & count[k];
        equal &= ~count[k];
      }
    }
    return more;
  }
};

static unsigned NextCarry(unsigned carry, const LifeState &active) {
  return (carry + TrailWindows(active).Count()) * 3 / 4;
}

LifeState SearchState::ForcedInactiveCells(
    const FrontierGeneration &gen,
    const LifeState &everActive,
    const LifeCountdown<maxCellActiveWindowGens> &activeTimer,
    const LifeCountdown<maxCellActiveStreakGens> &streakTimer) const {
  if (gen.gen < params->minFirstActiveGen) {
    return ~LifeState();
  }

  auto activePop = gen.active.GetPop();

  if (hasInteracted && !params->reportOscillators && gen.gen > interactionStart + params->maxActiveWindowGens)
    return ~LifeState();

  if (params->maxActiveCells != -1 && activePop > (unsigned)params->maxActiveCells)
    return ~LifeState();

  LifeState result;

  if (params->maxActiveCells != -1 && activePop == (unsigned)params->maxActiveCells)
    result |= ~gen.active; // Or maybe just return
  if (gSym.on && params->maxActiveCells != -1 && params->maxActiveCells - activePop < 8)
    result |= ~gen.active & gSym.largerOrbit[params->maxActiveCells - activePop];

  if (params->maxActiveFootprint != -1) {
    LifeState f = Footprint(gen.active);
    unsigned pop = f.GetPop();
    if (pop > (unsigned)params->maxActiveFootprint)
      return ~LifeState();
    result |= FootprintForced(f, params->maxActiveFootprint - pop);
  }

  if (params->maxActiveTrail != -1) {
    TrailWindows windows(gen.active);
    unsigned trail = lookaheadCarry + windows.Count();
    if (trail > (unsigned)params->maxActiveTrail)
      return ~LifeState();
    result |= windows.Forced(params->maxActiveTrail - trail);
  }

  if (params->activeBounds.first != -1 && activePop > 0) {
    result |= ~gen.active.BufferAround(params->activeBounds);
  }

  if (params->maxEverActiveCells != -1 && everActive.GetPop() == (unsigned)params->maxEverActiveCells) {
    result |= ~everActive; // Or maybe just return
  }
  if (gSym.on && params->maxEverActiveCells != -1) {   // orbits can step over the limit
    unsigned pop = everActive.GetPop(), limit = params->maxEverActiveCells;
    if (pop > limit)
      return ~LifeState();
    if (limit - pop < 8)
      result |= ~everActive & gSym.largerOrbit[limit - pop];
  }

  if (params->everActiveBounds.first != -1) {
    result |= ~everActive.BufferAround(params->everActiveBounds);
  }

  if (params->maxComponentActiveCells != -1 && activePop > (unsigned)params->maxComponentActiveCells) {
    for (auto &c : gen.active.Components()) {
      auto componentPop = c.GetPop();
      if(componentPop > (unsigned)params->maxComponentActiveCells)
        return ~LifeState();
      if(componentPop == (unsigned)params->maxComponentActiveCells)
        result |= ~gen.active & c.BigZOI();
    }
  }

  if (params->maxComponentEverActiveCells != -1 && everActive.GetPop() > (unsigned)params->maxComponentEverActiveCells) {
    for (auto &c : everActive.Components()) {
      auto componentPop = c.GetPop();
      if(componentPop > (unsigned)params->maxComponentEverActiveCells)
        return ~LifeState();
      if(componentPop == (unsigned)params->maxComponentEverActiveCells)
        result |= ~c & c.BigZOI();
    }
  }

  if (params->componentEverActiveBounds.first != -1) {
    for (auto &c : everActive.Components()) {
      auto wh = c.WidthHeight();
      if (wh.first > params->componentEverActiveBounds.first ||
          wh.second > params->componentEverActiveBounds.second)
        return ~LifeState();

      result |= ~c.BufferAround(params->componentEverActiveBounds) & c.BigZOI();
    }
  }

  if (params->maxCellActiveWindowGens != -1 &&
      hasInteracted &&
      gen.gen > interactionStart + (unsigned)params->maxCellActiveWindowGens)
    result |= activeTimer.finished;

  if (params->maxCellActiveStreakGens != -1 &&
      hasInteracted &&
      gen.gen > interactionStart + (unsigned)params->maxCellActiveStreakGens)
    result |= streakTimer.finished;

  if (params->maxCellStationaryDistance != -1) {
    LifeState unchanging = ~(gen.changes | (gen.next.unknown & ~gen.next.unknownStable));
    result |= unchanging.MatchLive(LifeState::NZOIAround({0, 0}, params->maxCellStationaryDistance));
  }

  return result;
}

LifeState SearchState::ForcedUnchangingCells(
    const FrontierGeneration &gen,
    const LifeState &everActive,
    const LifeCountdown<maxCellActiveWindowGens> &activeTimer,
    const LifeCountdown<maxCellActiveStreakGens> &streakTimer)
    const {
  LifeState result;
  if (params->maxChanges != -1) {
    unsigned changesPop = gen.changes.GetPop();
    if (changesPop > (unsigned)params->maxChanges)
      return ~LifeState();
    if (changesPop == (unsigned)params->maxChanges) {
      result |= ~gen.changes;
    }
  }

  if (params->maxComponentChanges != -1) {
    for (auto &c : gen.changes.Components()) {
      unsigned changesPop = c.GetPop();
      if (changesPop > (unsigned)params->maxComponentChanges)
        return ~LifeState();
      if (changesPop == (unsigned)params->maxComponentChanges) {
        result |= ~gen.changes & c.BigZOI();
      }
    }
  }

  if (params->changesBounds.first != -1) {
    result |= ~gen.changes.BufferAround(params->changesBounds);
  }

  if (params->componentChangesBounds.first != -1) {
    for (auto &c : gen.changes.Components()) {
      auto wh = c.WidthHeight();
      if (wh.first > params->componentChangesBounds.first ||
          wh.second > params->componentChangesBounds.second)
        return ~LifeState();

      result |= ~c.BufferAround(params->componentChangesBounds) & c.BigZOI();
    }
  }

  if (params->hasStator)
    result |= params->stator;

  return result;
}

bool SearchState::UpdateActive(FrontierGeneration &generation,
                               LifeCountdown<maxCellActiveWindowGens> &activeTimer,
                               LifeCountdown<maxCellActiveStreakGens> &streakTimer) {
  generation.active = generation.next.ActiveComparedTo(stable) & stable.dead0 & ~params->exempt;
  generation.changes = generation.next.ChangesComparedTo(generation.state) & stable.dead0 & ~params->exempt;

  everActive |= generation.active;

  generation.forcedInactive =
      ForcedInactiveCells(generation, everActive, activeTimer, streakTimer) &
      ~params->exempt;

  if (!(generation.active & generation.forcedInactive).IsEmpty())
    return false;

  generation.forcedUnchanging =
      ForcedUnchangingCells(generation, everActive, activeTimer, streakTimer) &
      ~params->exempt;

  if (!(generation.changes & generation.forcedUnchanging).IsEmpty())
    return false;

  return true;
}

// INT port: generic version. For a frontier cell, the current values of its
// 3x3 are known cells, or stable unknowns (cells that still equal the
// unknown stable background). Each allowed transition is checked by
// enumerating those stable unknowns: transitions with no consistent
// assignment are removed, and stable cells with the same value in every
// consistent assignment are forced. Cells with an active (non-stable)
// unknown in their 3x3 are skipped.
std::pair<bool, bool> SearchState::SetForced(FrontierGeneration &generation) {
  bool anyChanges = false;
  LifeState remainingCells = generation.frontierCells;
  // In a symmetric search each orbit is handled once, and transitions are set for all of it.
  auto forOrbit = [](std::pair<int, int> cell, auto f) {
    if (gSym.on)
      for (auto &c : gSym.Orbit(cell)) f(c);
    else
      f(cell);
  };
  for (auto cell = remainingCells.FirstOn(); cell != std::make_pair(-1, -1);
       forOrbit(cell, [&](auto c) { remainingCells.Erase(c); }), cell = remainingCells.FirstOn()) {

    generation.state.TransferStable(stable);
    generation.next.TransferStable(stable);

    auto allowedTransitions = generation.AllowedTransitions(stable, cell);
    if (allowedTransitions == Transition::IMPOSSIBLE)
      return {false, false};

    const LifeUnknownState &cur = generation.state;
    unsigned x = cell.first, y = cell.second;
    unsigned on9 = StableIndex9(cur.state, x, y);
    unsigned unk9 = StableIndex9(cur.unknown, x, y);
    unsigned unkStable9 = StableIndex9(cur.unknownStable, x, y);
    unsigned stableUnk9 = StableIndex9(stable.unknown, x, y);
    if ((unk9 & ~(unkStable9 & stableUnk9)) != 0)
      continue; // an active unknown nearby: nothing to deduce here

    auto pairOf = [](Transition t) -> int { // prev<<1 | next, or -1 for STABLE
      switch (t) {
      case Transition::OFF_TO_OFF: return 0;
      case Transition::OFF_TO_ON: return 1;
      case Transition::ON_TO_OFF: return 2;
      case Transition::ON_TO_ON: return 3;
      default: return -1;
      }
    };

    unsigned andMask = 511, orMask = 0;
    bool anyAssignment = false;
    Transition realised = Transition::IMPOSSIBLE;
    unsigned sub = 0;
    const bool *tiesOk = gSym.on ? gSym.TiesAt(x, y).ok.data() : nullptr;
    while (true) {
      unsigned xbits = on9 | sub;
      unsigned prev = (xbits >> 8) & 1, next = gIntRule.next[xbits];
      int pr = (int)(prev << 1 | next);
      bool ok = false;
      for (Transition t : {Transition::OFF_TO_OFF, Transition::OFF_TO_ON, Transition::ON_TO_OFF,
                           Transition::ON_TO_ON, Transition::STABLE_TO_STABLE}) {
        if ((allowedTransitions & t) != t || (tiesOk && !tiesOk[xbits])) continue;
        int want = pairOf(t);
        bool match = want >= 0 ? want == pr : prev == next;
        if (match) { ok = true; realised |= t; }
      }
      if (ok) { anyAssignment = true; andMask &= xbits; orMask |= xbits; }
      if (sub == unk9) break;
      sub = (sub - unk9) & unk9;
    }
    if (!anyAssignment)
      return {false, false};
    allowedTransitions &= realised;

    unsigned forcedOn = andMask & unk9, forcedOff = ~orMask & unk9 & 511u;
    for (unsigned b = 0; b < 9; b++) {
      if (!((forcedOn | forcedOff) >> b & 1)) continue;
      std::pair<int, int> c = {(int)((x + N + kPosDX[b]) % N), (int)((y + 64 + kPosDY[b]) & 63)};
      if (forcedOn >> b & 1) stable.SetOn(c); else stable.SetOff(c);
      anyChanges = true;
    }
    if (forcedOn | forcedOff) {
      generation.state.TransferStable(stable);
      generation.next.TransferStable(stable);
    }

    allowedTransitions = TransitionSimplify(allowedTransitions);

    // Force the transition to occur if it is the only one allowed
    if (TransitionIsSingleton(allowedTransitions)) {
      auto transition = allowedTransitions;
      generation.SetTransition(cell, transition);
      bool isActive = generation.state.TransitionIsActive(cell, transition);
      forOrbit(cell, [&](auto c) {
        generation.SetTransition(c, transition);
        generation.frontierCells.Erase(c);
      });
      if (isActive)
        forOrbit(cell, [&](auto c) { everActive.Set(c); });
    }
  }

  return {true, anyChanges};
}

std::tuple<bool, bool> SearchState::PopulateFrontier() {
  bool anyChanges = false;

  frontier.state.TransferStable(stable);

  LifeUnknownState lookahead = frontier.state;
  lookaheadCarry = trailCarry;
  unsigned gen = currentGen;

  auto lookaheadActiveTimer = activeTimer;
  auto lookaheadStreakTimer = streakTimer;

  for (unsigned i = 0; i < maxFrontierGens; i++) {
    gen++;

    FrontierGeneration generation;

    generation.state = lookahead;
    generation.next = lookahead.StepMaintaining(stable);
    generation.gen = gen;

    bool updateresult = UpdateActive(generation, lookaheadActiveTimer, lookaheadStreakTimer);
    if (!updateresult)
      return {false, false};

    if (params->maxActiveTrail != -1)
      lookaheadCarry = NextCarry(lookaheadCarry, generation.active);

    if (params->maxCellActiveWindowGens != -1) {
      lookaheadActiveTimer.Start(generation.active);
      lookaheadActiveTimer.Tick();
    }
    if (params->maxCellActiveStreakGens != -1) {
      lookaheadStreakTimer.Reset(~generation.active);
      lookaheadStreakTimer.Start(generation.active);
      lookaheadStreakTimer.Tick();
    }

    LifeState prevUnknownActive = generation.state.unknown & ~generation.state.unknownStable;
    LifeState becomeUnknown = (generation.next.unknown & ~generation.next.unknownStable) & ~prevUnknownActive;

    generation.frontierCells = becomeUnknown & ~prevUnknownActive.ZOI();

    if (i == 0)
      frontier = generation;

    auto [result, someForced] = SetForced(generation);
    if (!result)
      return {false, false};

    anyChanges = anyChanges || someForced;

    bool isInert = ((generation.state.state ^ generation.next.state) &
                   ~generation.state.unknown & ~generation.next.unknown)
                      .IsEmpty() ||
                  (stable.dead0 & ~params->exempt & ~generation.next.unknown).IsEmpty();

    if (isInert)
      break;

    lookahead = generation.next;
  }
  return {true, anyChanges};
}

bool SearchState::UpdateFrontierStrip(unsigned column) {
  stable.SynchroniseStateKnown();

  frontier.state.TransferStable(stable);

  auto stripState = frontier.state.state.GetStrip<4>(column);
  auto stripUnknown = frontier.state.unknown.GetStrip<4>(column);
  auto stripUnknownStable = frontier.state.unknownStable.GetStrip<4>(column);

  std::tie(stripState, stripUnknown, stripUnknownStable) = frontier.state.StepMaintainingStrip(stable, column);
  frontier.next.state.SetStrip<4>(column, stripState);
  frontier.next.unknown.SetStrip<4>(column, stripUnknown);
  frontier.next.unknownStable.SetStrip<4>(column, stripUnknownStable);

  lookaheadCarry = trailCarry;
  bool updateresult = UpdateActive(frontier, activeTimer, streakTimer);
  if (!updateresult)
    return false;

  return true;
}

std::pair<bool, bool> SearchState::TryAdvance() {
  bool didAdvance = false;
  bool done = false;
  while (!done) {
    if (!(frontier.next.unknown & ~frontier.next.unknownStable).IsEmpty())
      break;

    didAdvance = true;

    frontier.state = frontier.next;
    frontier.next = frontier.next.StepMaintaining(stable);
    currentGen += 1;

    LifeState active = frontier.state.ActiveComparedTo(stable) & stable.dead0 & ~params->exempt;
    everActive |= active;

    if (params->maxActiveTrail != -1)
      trailCarry = NextCarry(trailCarry, active);

    if (params->maxCellActiveWindowGens != -1) {
      activeTimer.Start(active);
      activeTimer.Tick();
    }

    if (params->maxCellActiveStreakGens != -1) {
      streakTimer.Reset(~active);
      streakTimer.Start(active);
      streakTimer.Tick();
    }

    // INT port: branching no longer marks the interaction start
    if (!hasInteracted && !active.IsEmpty()) {
      hasInteracted = true;
      interactionStart = currentGen - 1;
      *stableAtInteraction = stable;
    }

    if (hasInteracted && params->requireEscape) {
      // Exact prune: nothing anywhere differs from the stable state (and no cell is
      // undetermined), so the rest of the evolution is the still life itself (no B0):
      // nothing can escape. Checked on the whole grid, not just the catalyst zone.
      const LifeUnknownState &fs = frontier.state;
      bool undetermined = !(fs.unknown & ~fs.unknownStable).IsEmpty() ||
                          !(~fs.unknown & stable.unknown).IsEmpty();
      if (!undetermined && fs.ActiveComparedTo(stable).IsEmpty())
        return {false, false};
    }

    if (hasInteracted) {
      bool isRecovered = active.IsEmpty();

      if (isRecovered)
        recoveredTime++;
      else
        recoveredTime = 0;

      if (isRecovered && recoveredTime == params->minStableInterval) {
        if(!params->reportOscillators)
          RecordSolution();
        if(!params->continueAfterSuccess)
          return {false, false};
      }

      if (currentGen > interactionStart + params->maxActiveWindowGens) {
        if (params->reportOscillators)
          RecordOscillator();

        return {false, false};
      }
    } else {
      if (currentGen >= params->maxFirstActiveGen)
        return {false, false};
    }
  }

  return {true, didAdvance};
}

bool SearchState::CalculateFrontier() {

  unsigned rounds = 0;

  bool anyChanges = true;
  while (anyChanges) {
    anyChanges = false;

    rounds++;
    if (rounds > maxCalculateRounds)
      break;

    auto [consistent, someChanges] = PopulateFrontier();
    if (!consistent) {
      return false;
    }
    anyChanges = anyChanges || someChanges;

    // This is more important now than in old Barrister: we otherwise
    // spend a fair bit of time searching uncompletable parts of the
    // search space

    LifeState toTest = stable.Vulnerable() & stable.Differences(lastTest).ZOI();
    lastTest = stable;
    auto propagateResult = stable.TestUnknowns(toTest);

    if (!propagateResult.consistent) {
      return false;
    }
    anyChanges = anyChanges || propagateResult.changed;

    propagateResult = stable.Propagate();
    if (!propagateResult.consistent) {
      return false;
    }
    anyChanges = anyChanges || propagateResult.changed;

    stable.SanityCheck();
  }

  if (params->hasForbidden) {
    for(auto &f : params->forbiddens) {
      bool allKnown = (f.mask & stable.unknown).IsEmpty();
      if (!allKnown)
        continue;
      bool matches = ((stable.state ^ f.state) & f.mask).IsEmpty();
      if (allKnown && matches)
        return false;
    }
  }

  frontier.state.TransferStable(stable);
  frontier.next.TransferStable(stable);

  auto [consistent, didAdvance] = TryAdvance();
  if (!consistent)
    return false;

  if (didAdvance) {
    // We have to start over
    [[clang::musttail]]
    return CalculateFrontier();
  }

  return true;
}

bool SearchState::RefineFrontier() {
  stable.SynchroniseStateKnown();

  frontier.state.TransferStable(stable);
  frontier.next.TransferStable(stable);

  lookaheadCarry = trailCarry;
  bool updateresult = UpdateActive(frontier, activeTimer, streakTimer);
  if (!updateresult) {
    return false;
  }

  auto [consistent, changed] = SetForced(frontier);
  if (!consistent) {
    return false;
  }

  return true;
}

std::pair<unsigned, std::pair<int, int>> SearchState::ChooseBranchCell() const {
  // unsigned stopGen = std::min(frontier.size, maxBranchingGens);

  // Prefer unknown stable cells?
  // Prefer lower numbers of possible transitions?
  // Prefer cells where all options are active?
  // for (unsigned i = 0; i < generations.size(); i++) {
  //   std::pair<int, int> branchCell = generations[i].frontierCells.FirstOn();
  //   if (branchCell.first != -1) {
  //     auto allowedTransitions = ::AllowedTransitions(generations[i], stable, branchCell);
  //     if ((allowedTransitions & Transition::STABLE_TO_STABLE) != Transition::STABLE_TO_STABLE)
  //     // if(TransitionCount(allowedTransitions) <= 3)
  //       return {i, branchCell};
  //   }
  // }
  // for (unsigned i = frontier.start; i < frontier.start + stopGen; i++) {
  //   auto &g = frontier.generations[i];
  //   auto branchCell = g.frontierCells.FirstOn();
  //   if (branchCell.first != -1)
  //     return {i, branchCell};
  // }

  LifeState remainingCells = frontier.frontierCells;
  for (auto cell = remainingCells.FirstOn(); cell != std::make_pair(-1, -1);
       remainingCells.Erase(cell), cell = remainingCells.FirstOn()) {
    auto allowedTransitions = frontier.AllowedTransitions(stable, cell);
    if(TransitionCount(allowedTransitions) <= 2)
      return {0, cell};
  }

  auto branchCell = frontier.frontierCells.FirstOn();
  if (branchCell.first != -1)
    return {0, branchCell};

  return {0, {-1, -1}};
}

// Branches dropped because no cell could be chosen to branch on: completions may be lost there.
static std::atomic<unsigned long> gCrudePrunes{0};
struct NodeCount { std::atomic<unsigned long> n{0}; ~NodeCount(){ if (getenv("INTDBG")) fprintf(stderr, "nodes %lu\n", n.load());} };
inline NodeCount gNodes;

// Progress: a node's weight counts as done when its subtree is finished, so the
// total reaches 1 when the search ends. Treats both halves of every branch as
// the same size, so it is only a rough guide (it tends to jump).
static std::atomic<double> gProgressDone{0};
static void AddProgress(double w) {
  double cur = gProgressDone.load(std::memory_order_relaxed);
  while (!gProgressDone.compare_exchange_weak(cur, cur + w, std::memory_order_relaxed)) {}
}
static auto gStartTime = std::chrono::steady_clock::now();
static auto gLastProgress = std::chrono::steady_clock::now();
static std::atomic<size_t> gSolutionsSoFar{0};
static thread_local char gPath[33] = "";   // the current node's first 32 branch choices
void WriteResultsFile(const std::string &path, std::vector<Solution> &pats, const std::string &note);
static void ResetProgress() {
  gProgressDone = 0;
  gPath[0] = 0;
  gStartTime = gLastProgress = std::chrono::steady_clock::now();
}
static std::mutex gProgressMutex;
static std::atomic<size_t> gTasksDone{0};
static size_t gTasksTotal = 0;
static void MaybePrintProgress() {
  std::unique_lock<std::mutex> lock(gProgressMutex, std::try_to_lock);
  if (!lock.owns_lock())
    return;
  auto now = std::chrono::steady_clock::now();
  if (now - gLastProgress < std::chrono::seconds(10))
    return;
  gLastProgress = now;
  double secs = std::chrono::duration<double>(now - gStartTime).count();
  char tasks[64] = "";
  if (gTasksTotal)
    snprintf(tasks, sizeof tasks, ", tasks %zu/%zu", gTasksDone.load(), gTasksTotal);
  fprintf(stderr, "progress: %.4f%% (rough)%s, path %s, %lu nodes, %zu solutions, %.0f s\n",
          100.0 * gProgressDone.load(), tasks, gPath, gNodes.n.load(), gSolutionsSoFar.load(), secs);
}
// The results file is rewritten at most every 10 s (rewriting it after every
// solution made long runs quadratic), at the end, and on Ctrl-C.
// While running, the results file holds the solutions in the order found
// (gLive); the final file is in search order.
static auto gLastResultsWrite = std::chrono::steady_clock::now();
static volatile std::sig_atomic_t gInterrupted = 0;
static std::mutex gLiveMutex;
static std::vector<Solution> gLive;
static const std::string *gResultsPath = nullptr;
static void OnInterrupt(int) { gInterrupted = 1; }
static void MaybeWriteResults(bool force) {
  if (!gResultsPath)
    return;
  std::unique_lock<std::mutex> lock(gLiveMutex, std::try_to_lock);
  if (!lock.owns_lock())
    return;
  auto now = std::chrono::steady_clock::now();
  if (!force && now - gLastResultsWrite < std::chrono::seconds(10))
    return;
  gLastResultsWrite = now;
  WriteResultsFile(*gResultsPath, gLive, "search still running");
}
struct ProgressGuard {   // adds the node's weight minus what its children took
  double &passed; double weight;
  ~ProgressGuard() { AddProgress(weight - passed); }
};

// Task split (normal mode): the tree is first walked to depth split-depth; each
// node there becomes a task, and solutions found above that depth are kept in
// order between them. Tasks run on `threads` threads; their outputs are joined
// in task order, so stdout and the results equal a single-threaded run.
static thread_local std::ostream *gOut = &std::cout;
struct Task {
  bool run = false, done = false;
  std::optional<SearchState> st;
  LifeStableState sai;           // stable state at interaction, as the node saw it
  std::vector<Solution> sols;
  std::string out;
};
// Dynamic split: while some thread is idle and nothing is queued, a node about
// to branch hands its second branch to the queue as a Node and runs the first
// one itself. Afterwards it runs the second branch too unless a thief claimed it;
// then a Marker records where the thief's output goes, so the joined output is in
// single-threaded order. A top task is done when it and all its handed-off
// branches are finished; only then is its output joined (Flatten).
struct Node {
  std::unique_ptr<SearchState> st;     // heap: an inline optional kept the full size after reset
  std::unique_ptr<LifeStableState> sai;
  Node *parent = nullptr;
  long top = -1;                       // index into the top task list, for roots
  std::atomic<int> claimed{0};
  std::atomic<int> outstanding{1};     // own run + claimed handed-off branches
  std::atomic<int> refs{2};            // queue + the handing node (or its Marker)
  struct Marker { size_t textPos, solCount; Node *child; };
  std::vector<Marker> markers;
  std::string out;
  std::vector<Solution> sols;
};
static thread_local Node *gCurNode = nullptr;
static std::mutex gQueueMutex;
static std::deque<Node *> gQueue;
static void Release(Node *n) {
  if (--n->refs == 0) delete n;
}
static void ReleaseTree(Node *n) {   // the Markers' references, after Flatten
  for (auto &m : n->markers) { ReleaseTree(m.child); Release(m.child); }
  n->markers.clear();
}
static std::atomic<int> gIdle{0}, gQueueLen{0};
static std::atomic<long> gHandoffs{0}, gSteals{0};
static bool gDynamicSplit = true;
static void Flatten(const Node *n, std::string &out, std::vector<Solution> &sols) {
  size_t pos = 0, si = 0;
  for (auto &m : n->markers) {
    out.append(n->out, pos, m.textPos - pos);
    sols.insert(sols.end(), n->sols.begin() + si, n->sols.begin() + m.solCount);
    pos = m.textPos; si = m.solCount;
    Flatten(m.child, out, sols);
  }
  out.append(n->out, pos, std::string::npos);
  sols.insert(sols.end(), n->sols.begin() + si, n->sols.end());
}
static void (*gTopFinished)(Node *) = nullptr;   // set by RunTasks
static void FinishOne(Node *n) {
  if (--n->outstanding != 0)
    return;
  if (n->parent) FinishOne(n->parent);
  else gTopFinished(n);
}
static void RunNode(Node *n) {
  std::ostringstream os;
  std::ostream *savedOut = gOut;
  Node *savedNode = gCurNode;
  gOut = &os;
  gCurNode = n;
  std::vector<Solution> sols;
  LifeStableState sai = *n->sai;
  SearchState st = std::move(*n->st);
  n->st.reset();
  n->sai.reset();
  st.allSolutions = &sols;
  st.stableAtInteraction = &sai;
  st.SearchStep();
  n->out = os.str();
  n->sols = std::move(sols);
  gOut = savedOut;
  gCurNode = savedNode;
  FinishOne(n);
}

static bool gCollecting = false;
static unsigned gSplitDepth = 10;
static std::vector<Task> *gTasks = nullptr;
static std::ostringstream gCollectOut;
static std::vector<Solution> gCollectSols;
static void FlushCollected() {
  if (gCollectSols.empty() && gCollectOut.str().empty())
    return;
  Task t;
  t.done = true;
  t.sols = std::move(gCollectSols);
  t.out = gCollectOut.str();
  gCollectSols.clear();
  gCollectOut.str("");
  gTasks->push_back(std::move(t));
}

void SearchState::SearchStep() {
  unsigned long nodeNo = ++gNodes.n;
  double passed = 0;
  ProgressGuard guard{passed, weight};
  if (gInterrupted)
    return;
  if (gCollecting && depth >= gSplitDepth) {
    passed = weight;   // counted when the task runs
    gNodes.n--;
    FlushCollected();
    Task t;
    t.run = true;
    t.st.emplace(*this);
    t.sai = *stableAtInteraction;
    gTasks->push_back(std::move(t));
    return;
  }
  if ((nodeNo & 4095) == 0) {
    MaybePrintProgress();
    MaybeWriteResults(false);
  }
#ifdef DEBUG
  if (params->hasOracle) {
    if (!stable.CompatibleWith(params->oracle))
      return;
  }
#endif

  if(frontier.frontierCells.IsEmpty() || timeSincePropagate >= maxBranchFastCount){
    bool consistent = CalculateFrontier();
    if (!consistent)
      return;
    timeSincePropagate = 0;

    stable.SanityCheck();
    // SanityCheck();
  } else {
    timeSincePropagate++;

    bool consistent = RefineFrontier();
    if (!consistent)
      return;

    if (frontier.frontierCells.IsEmpty()) {
      bool consistent = CalculateFrontier();
      if (!consistent)
        return;
      timeSincePropagate = 0;
    }
  }

  auto [i, branchCell] = ChooseBranchCell();
  if (branchCell.first == -1) {
    if (getenv("INTDBG")) std::cerr << "PRUNE no-branch-cell gen " << currentGen << std::endl;
    gCrudePrunes++;
    return; // INT port: nothing to branch on (prunes; crude)
  }

  // INT port: branch on the value of an unknown stable cell in the frontier
  // cell's 3x3 instead of on the frontier cell's transition. The transition
  // branch relied on Life count reasoning to resolve the cell's next state.
  stable.SynchroniseStateKnown(branchCell);
  frontier.state.TransferStable(stable);
  LifeState nb;
  nb.Set(branchCell);
  nb = nb.ZOI() & stable.unknown;
  auto valueCell = nb.FirstOn();
  if (valueCell.first == -1) {
    LifeState z;
    z.Set(branchCell);
    z = z.ZOI();
    if ((z & frontier.state.unknown).IsEmpty()) {
      // The stored next generation is stale (its neighbourhood became known
      // after it was computed): recompute the frontier instead of pruning.
      frontier.frontierCells = LifeState();
      passed = weight;   // the repeated step below counts this node's share
      return SearchStep();
    }
    if (getenv("INTDBG")) std::cerr << "PRUNE active-unknown-neighbour gen " << currentGen << std::endl;
    gCrudePrunes++;
    return; // INT port: active unknown nearby, no stable cell to branch on (prunes; crude)
  }

  // Hand off the second branch if a thread is idle (see Node).
  bool handoff = gDynamicSplit && gCurNode &&
                 gQueueLen.load(std::memory_order_relaxed) < gIdle.load(std::memory_order_relaxed);
  Node *given = nullptr;
  if (handoff) {
    SearchState second = *this;
    second.weight = weight / 2;
    second.depth = depth + 1;
    second.stable.SetOn(valueCell);
    second.stable.SynchroniseStateKnown(valueCell);
    if (second.stable.PropagateStrip(valueCell.first).consistent) {
      second.frontier.frontierCells = LifeState();
      given = new Node;
      given->st = std::make_unique<SearchState>(std::move(second));
      given->sai = std::make_unique<LifeStableState>(*stableAtInteraction);
      given->parent = gCurNode;
      gCurNode->outstanding++;
      std::lock_guard<std::mutex> lock(gQueueMutex);
      gQueue.push_back(given);
      gQueueLen++;
      gHandoffs++;
    }
  }

  for (int v = 0; v < 2; v++) {
    if (v == 1 && handoff) {
      if (!given)
        continue;   // second branch inconsistent
      passed += weight / 2;
      if (given->claimed.exchange(1) == 0) {   // nobody took it: run it here
        gCurNode->outstanding--;
        SearchState second = std::move(*given->st);
        given->st.reset();
        given->sai.reset();
        Release(given);   // the thief that pops it releases the queue's reference
        if (depth < 32) { gPath[depth] = '1'; gPath[depth + 1] = 0; }
        second.SearchStep();
      } else {
        gSteals++;
        gCurNode->markers.push_back({(size_t)gOut->tellp(), allSolutions->size(), given});   // keeps our reference
      }
      continue;
    }

    SearchState newSearch = *this;
    newSearch.weight = weight / 2;
    newSearch.depth = depth + 1;
    if (depth < 32) {   // path string: 0 = first branch (cell off), 1 = second (cell on)
      gPath[depth] = '0' + v;
      gPath[depth + 1] = 0;
    }
    if (v == 0) newSearch.stable.SetOff(valueCell); else newSearch.stable.SetOn(valueCell);
    newSearch.stable.SynchroniseStateKnown(valueCell);

    auto propagateResult = newSearch.stable.PropagateStrip(valueCell.first);
    if (!propagateResult.consistent)
      continue;

    newSearch.frontier.frontierCells = LifeState(); // force a full recompute
    passed += newSearch.weight;
    newSearch.SearchStep();
  }
}

SearchState::SearchState(SearchParams &inparams,
                         std::vector<Solution> &outsolutions,
                         std::set<std::string> &outrotors,
                         LifeStableState &inStableAtInteraction)
    : currentGen{0}, hasInteracted{false}, interactionStart{0} {
  params = &inparams;
  allSolutions = &outsolutions;
  seenRotors = &outrotors;
  stableAtInteraction = &inStableAtInteraction;

  stable = inparams.stable;
  frontier.state = inparams.startingState;
  frontier.next = frontier.state.StepMaintaining(stable);

  timeSincePropagate = 0;

  everActive = LifeState();
  activeTimer = LifeCountdown<maxCellActiveWindowGens>(params->maxCellActiveWindowGens);
  streakTimer = LifeCountdown<maxCellActiveStreakGens>(params->maxCellActiveStreakGens);

  TryAdvance();
}

void SearchState::PrintSolution(const Solution &solution) {
  (*gOut) << "Winner:" << std::endl;
  (*gOut) << "x = 0, y = 0, rule = LifeBellman" << std::endl;
  LifeState state = params->startingState.state | solution.stable.state;
  LifeState marked = solution.stable.unknown | solution.stable.state;
  LifeState startingOff = (params->stable.state & ~params->startingState.state);
  state &= ~startingOff;
  marked &= ~startingOff;
  (*gOut) << LifeBellmanRLEFor(state, marked) << std::endl;

  switch (solution.completionResult) {
  case CompletionResult::COMPLETED:
    (*gOut) << "Completed:" << std::endl;
    (*gOut) << solution.state.RLE() << std::endl;
  break;
  case CompletionResult::INCONSISTENT:
    (*gOut) << "Completion Failed: Inconsistent" << std::endl;
    (*gOut) << LifeState().RLE() << std::endl;
  break;
  case CompletionResult::TIMEOUT:
    (*gOut) << "Completion Failed: Timeout" << std::endl;
    (*gOut) << LifeState().RLE() << std::endl;
  break;
  }
}

void SearchState::RecordOscillator() {
  unsigned period = DeterminePeriod(frontier.state, stable);
  if (period >= params->reportOscillatorsMinPeriod) {
    (*gOut) << "Oscillating! Period: " << period << std::endl;

    if(!(everActive.ZOI() & stable.unknown).IsEmpty()) {
      auto [result, completed] = stable.CompleteStable(
          params->stabiliseResultsTimeout, params->minimiseResults);
      if(!completed.IsEmpty()) {
        stable.SetOn(completed);
        stable.SetOff(~completed);
        frontier.state.TransferStable(stable);
      }
    }

    for(auto &r : GetSeparatedRotorDesc(frontier.state, stable, period)) {
      auto rotorDesc = r.ToString();
      if (seenRotors->contains(rotorDesc))
        (*gOut) << "Known Rotor: " << rotorDesc << std::endl;
      else {
        seenRotors->insert(rotorDesc);
        (*gOut) << "New Rotor: " << rotorDesc << std::endl;
        RecordSolution();
      }
    }
  }
}

void SearchState::RecordSolution() {
  Solution solution;
  solution.stable = stable;
  solution.interactionStable = *stableAtInteraction;
  solution.interactionGen = interactionStart;
  solution.recoveryGen = currentGen - params->minStableInterval + 1;

  if (params->stabiliseResults) {
    std::tie(solution.completionResult, solution.completed) = stable.CompleteStable(params->stabiliseResultsTimeout, params->minimiseResults);
  }

  LifeState startingActive = params->startingState.state & ~params->stable.state;
  LifeState startingStableOff = params->stable.state & ~params->startingState.state;

  solution.state = (stable.state | startingActive | solution.completed) & ~startingStableOff;

  // INT port: exact re-check, since the still-life solver and completion
  // are Life's. Only meaningful when the completion succeeded.
  if (!params->metasearch && params->stabiliseResults && solution.completionResult == CompletionResult::COMPLETED) {
    LifeState still = (stable.state | solution.completed) & ~startingStableOff;
    LifeState stepped = still;
    stepped.Step();
    bool isStill = stepped == still;

    LifeState cur = solution.state;
    unsigned T = solution.recoveryGen + params->minStableInterval;
    for (unsigned g = 0; g < T; g++)
      cur.Step();
    LifeState catalyst = still & ~(params->startingState.state & ~params->stable.state);
    bool recovered = ((cur ^ catalyst) & catalyst.ZOI()).IsEmpty();
    (*gOut) << "INT check: still-life=" << (isStill ? "yes" : "NO")
              << " catalyst-region-restored-at-gen-" << T << "=" << (recovered ? "yes" : "NO")
              << std::endl;
  }

  allSolutions->push_back(solution);
  gSolutionsSoFar++;

  if (!params->metasearch) {
    PrintSolution(solution);
    {
      std::lock_guard<std::mutex> lock(gLiveMutex);
      gLive.push_back(solution);
    }
    MaybeWriteResults(false);
  }
}

void SearchState::SanityCheck() {
#ifdef DEBUG
  frontier.state.SanityCheck(stable);
  assert((stable.state & stable.unknown).IsEmpty());

  LifeStableState copy = stable;
  auto result = copy.Propagate();
  assert(result.consistent);
  assert(copy == stable); // The stable state should be fully propagated

  LifeStableState copycopy = copy;
  copycopy.Propagate();
  assert(copycopy == copy);

  LifeUnknownState startingStable = {stable.state, stable.unknown, stable.unknown};
  LifeUnknownState steppedStable = startingStable.StepMaintaining(stable);

  assert(startingStable == steppedStable);
#endif
}

void PrintSummary(std::vector<Solution> &pats, std::ostream &out) {
  out << "x = 0, y = 0, rule = " << gIntRule.name << std::endl;
  for (unsigned i = 0; i < pats.size(); i += 8) {
    std::vector<Solution> rowSolutions = std::vector<Solution>(pats.begin() + i, pats.begin() + std::min((unsigned)pats.size(), i + 8));
    std::vector<LifeState> row;
    for (auto &s : rowSolutions) {
      row.push_back(s.state);
    }
    out << RowRLE(row) << std::endl;
  }
}

void PrintSummary(std::vector<Solution> &pats) {
  PrintSummary(pats, std::cout);
}

// Rewrites the results file (via a temporary file, so it is never half-written).
void WriteResultsFile(const std::string &path, std::vector<Solution> &pats, const std::string &note) {
  if (path.empty())
    return;
  std::string tmp = path + ".tmp";
  {
    std::ofstream f(tmp);
    f << "#C " << pats.size() << " solution(s), " << note << std::endl;
    PrintSummary(pats, f);
  }
  std::rename(tmp.c_str(), path.c_str());
}

bool PassesFilters(const SearchParams &params, const Solution &solution) {
  LifeUnknownState state = params.startingState;
  state.TransferStable(solution.stable);

  unsigned filterTime = 0;
  for (auto &f : params.filters) {
    filterTime = std::max(filterTime, f.gen);
  }

  std::vector<bool> filterPassed(params.filters.size(), false);
  for (unsigned i = 0; i < filterTime; i++) {
    state = state.StepMaintaining(solution.stable);

    if (i < solution.interactionGen)
      continue;

    for (unsigned fi = 0; fi < params.filters.size(); fi++) {
      auto &f = params.filters[fi];

      if (!(state.unknown & f.mask).IsEmpty())
        break;

      bool shouldCheck = f.type == FilterType::EVER || (f.type == FilterType::EXACT && i+1 == f.gen);
      if (shouldCheck && ((state.state ^ f.state) & f.mask).IsEmpty())
        filterPassed[fi] = true;
    }
  }

  for (bool b : filterPassed) {
    if (!b)
      return false;
  }
  return true;
}

std::vector<Solution> TrimSolutions(SearchParams &params, std::vector<Solution> &solutions) {
  unsigned maxGen = params.maxFirstActiveGen + params.maxActiveWindowGens + params.minStableInterval;

  // A list of hashes per generation
  std::vector<std::vector<std::pair<uint64_t, Solution>>> hashes(maxGen);
  for (auto &s : solutions) {
    LifeStableState clearedStable = s.stable.ClearUnmodified();
    LifeUnknownState state = params.startingState;
    state.TransferStable(clearedStable);

    LifeState stator = clearedStable.dead0 & ~clearedStable.unknown;

    // Fast forward to when the catalyst has just recovered
    for (unsigned i = 0; i < s.recoveryGen; i++) {
      state = state.StepMaintaining(clearedStable);
      stator &= ~state.ActiveComparedTo(clearedStable);
    }

    s.stator = stator;

    // Add hashes to the list until the catalyst is destroyed/interacted with a second time
    for (unsigned i = s.recoveryGen; i < maxGen; i++) {
      bool isRecovered = ((clearedStable.state ^ state.state) & clearedStable.dead0 & ~params.exempt).IsEmpty();
      if (!isRecovered) {
        break;
      }

      LifeState perturbed = state.state & ~clearedStable.dead0;

      uint64_t hash = perturbed.GetHash();
      bool hashSeen = false;
      for (auto &[oldhash, oldsolution] : hashes[i]) {
        if (hash == oldhash) {
          if (s < oldsolution) {
            oldsolution = s;
          }
          hashSeen = true;
        }
      }
      if (!hashSeen) {
        hashes[i].push_back({hash, s});
      }

      state = state.StepMaintaining(clearedStable);
    }
  }

  std::map<Solution, unsigned> counts;
  for (auto &g : hashes) {
    for (auto &[hash, s] : g) {
      counts[s]++;
    }
  }

  std::vector<Solution> results;
  for (auto &[s, count] : counts) {
    if (count >= params.minTrimHashes)
      results.push_back(s);
  }

  return results;
}

#include "Distinct.inc"
static void WriteDistinct(SearchParams &params, std::vector<Solution> &allSolutions, bool print, const std::string &state);

void MetaSearchStep(unsigned round, std::vector<Solution> &allSolutions, SearchParams &params) {
  std::vector<Solution> roundSolutions;
  std::set<std::string> seenRotors;
  LifeStableState stableAtInteraction;

  std::cerr << "Depth: " << round << std::endl;
  std::cerr << "x = 0, y = 0, rule = LifeBellman" << std::endl;
  std::cerr << LifeBellmanRLEFor(params.stable.state | params.startingState.state, params.stable.unknown | params.stable.state) << std::endl;

  SearchState search(params, roundSolutions, seenRotors, stableAtInteraction);
  ResetProgress();
  search.SearchStep();

  auto trimmed = TrimSolutions(params, roundSolutions);

  std::vector<Solution> filtered;
  for (auto &s : trimmed) {
    if (PassesFilters(params, s))
      filtered.push_back(s);
  }
  allSolutions.insert(allSolutions.end(), filtered.begin(), filtered.end());

  if (filtered.size() > 0) {
    std::cout << "Winner!" << std::endl;
    PrintSummary(filtered);
    WriteResultsFile(params.outputFile, allSolutions, "metasearch still running (written after each round)");
  }

  if (round == params.metasearchRounds) {
    return;
  }

  for (auto &s : trimmed) {
    SearchParams newParams = params;
    newParams.minFirstActiveGen = s.interactionGen;
    newParams.stable = s.interactionStable.Graft(s.stable);
    newParams.startingState.TransferStable(newParams.stable);
    newParams.exempt |= newParams.stable.dead0 & ~s.stator;
    newParams.stator |= s.stator;
    if (round == 1) {
      newParams.minFirstActiveGen = std::max(s.interactionGen, params.minMetaFirstActiveGen);
      newParams.maxFirstActiveGen = params.maxMetaFirstActiveGen;
    }

    if (gInterrupted)
      return;
    MetaSearchStep(round + 1, allSolutions, newParams);
  }
}

void MetaSearch(SearchParams &params) {
  std::vector<Solution> allSolutions;
  MetaSearchStep(1, allSolutions, params);
  if (gInterrupted) {
    WriteResultsFile(params.outputFile, allSolutions, "metasearch interrupted (finished rounds only)");
    WriteDistinct(params, allSolutions, false, "metasearch interrupted");
    fprintf(stderr, "interrupted: %zu solutions written to %s\n", allSolutions.size(), params.outputFile.c_str());
    exit(130);
  }
  std::cout << "Summary!" << std::endl;
  PrintSummary(allSolutions);
  WriteResultsFile(params.outputFile, allSolutions, "metasearch complete");
  WriteDistinct(params, allSolutions, true, "metasearch complete");
}

// ---- task runner, resume file, distinct / history output (barint) ----
static_assert(std::is_trivially_copyable_v<Solution>, "resume file stores Solution as raw bytes");

static uint64_t InputHash(const std::string &text, unsigned splitDepth) {
  uint64_t h = 1469598103934665603ull;   // FNV-1a
  for (unsigned char c : text) { h ^= c; h *= 1099511628211ull; }
  h ^= splitDepth; h *= 1099511628211ull;
  return h;
}
template <class T> static void PutRaw(std::ostream &f, const T &v) { f.write((const char *)&v, sizeof v); }
template <class T> static bool GetRaw(std::istream &f, T &v) { return (bool)f.read((char *)&v, sizeof v); }

// Raw binary of the finished run-tasks; only this build reads it back.
static void WriteResume(const std::string &path, uint64_t hash, std::vector<Task> &tasks,
                        std::unique_ptr<std::atomic<bool>[]> &done) {
  std::string tmp = path + ".tmp";
  {
    std::ofstream f(tmp, std::ios::binary);
    f << "barint-resume-1\n";
    PutRaw(f, hash);
    PutRaw(f, (uint64_t)tasks.size());
    for (size_t i = 0; i < tasks.size(); i++) {
      if (!tasks[i].run || !done[i].load())
        continue;
      PutRaw(f, (uint64_t)i);
      PutRaw(f, (uint64_t)tasks[i].out.size());
      f.write(tasks[i].out.data(), tasks[i].out.size());
      PutRaw(f, (uint64_t)tasks[i].sols.size());
      for (auto &sol : tasks[i].sols)
        PutRaw(f, sol);
    }
  }
  std::rename(tmp.c_str(), path.c_str());
}
static size_t ReadResume(const std::string &path, uint64_t hash, std::vector<Task> &tasks) {
  std::ifstream f(path, std::ios::binary);
  if (!f) { std::cerr << "no resume file " << path << std::endl; exit(1); }
  std::string magic;
  std::getline(f, magic);
  uint64_t h, n;
  if (magic != "barint-resume-1" || !GetRaw(f, h) || !GetRaw(f, n)) { std::cerr << path << " is not a barint resume file" << std::endl; exit(1); }
  if (h != hash || n != tasks.size()) {
    std::cerr << path << " belongs to a different input, split-depth or build (" << n << " tasks there, " << tasks.size() << " here)" << std::endl;
    exit(1);
  }
  size_t count = 0;
  uint64_t i, len, ns;
  while (GetRaw(f, i)) {
    if (i >= tasks.size() || !tasks[i].run || !GetRaw(f, len)) { std::cerr << path << " is damaged" << std::endl; exit(1); }
    tasks[i].out.resize(len);
    f.read(tasks[i].out.data(), len);
    GetRaw(f, ns);
    tasks[i].sols.resize(ns);
    for (auto &sol : tasks[i].sols)
      GetRaw(f, sol);
    if (!f) { std::cerr << path << " is damaged" << std::endl; exit(1); }
    tasks[i].done = true;
    tasks[i].st.reset();
    count++;
  }
  return count;
}

// Returns the solutions in search order; sets interrupted if Ctrl-C stopped it.
static std::vector<Solution> RunTasks(SearchParams &params, std::set<std::string> &seenRotors,
                                      unsigned threads, const std::string &resumePath, bool resume,
                                      uint64_t hash, bool &interrupted) {
  std::vector<Task> tasks;
  gTasks = &tasks;
  gCollecting = true;
  LifeStableState rootSai;
  {
    std::ostream *saved = gOut;
    gOut = &gCollectOut;
    SearchState root(params, gCollectSols, seenRotors, rootSai);
    ResetProgress();
    root.SearchStep();
    gOut = saved;
  }
  FlushCollected();
  gCollecting = false;

  size_t nrun = 0;
  for (auto &t : tasks) nrun += t.run;
  gTasksTotal = nrun;
  std::unique_ptr<std::atomic<bool>[]> done(new std::atomic<bool>[tasks.size()]);
  for (size_t i = 0; i < tasks.size(); i++) done[i] = !tasks[i].run;
  if (resume) {
    size_t loaded = ReadResume(resumePath, hash, tasks);
    for (size_t i = 0; i < tasks.size(); i++)
      if (tasks[i].run && tasks[i].done) {
        done[i] = true;
        AddProgress(1.0 / (1ull << std::min(params.splitDepth, 60u)));   // rough: tasks sit at split-depth
        gSolutionsSoFar += tasks[i].sols.size();
      }
    gTasksDone = loaded;
    std::cerr << "resumed: " << loaded << " of " << nrun << " tasks already done" << std::endl;
  }
  std::cerr << nrun << " tasks at depth " << params.splitDepth << " on " << threads << " thread" << (threads == 1 ? "" : "s") << std::endl;

  // Workers take top tasks in order, and handed-off branches from the queue first.
  static std::vector<Task> *sTasks; static std::atomic<bool> *sDone;
  sTasks = &tasks; sDone = done.get();
  gTopFinished = [](Node *n) {
    if (gInterrupted) return;   // a branch may have stopped early: not done
    Task &t = (*sTasks)[n->top];
    t.out.clear(); t.sols.clear();
    Flatten(n, t.out, t.sols);
    ReleaseTree(n);
    n->out.clear(); n->out.shrink_to_fit(); n->sols.clear(); n->sols.shrink_to_fit();
    t.st.reset();
    gTasksDone++;
    sDone[n->top] = true;
  };
  std::vector<std::unique_ptr<Node>> tops(tasks.size());
  std::atomic<size_t> next{0};
  std::atomic<int> busy{0};
  auto worker = [&]() {
    for (;;) {
      if (gInterrupted) return;
      Node *n = nullptr;
      {
        std::lock_guard<std::mutex> lock(gQueueMutex);
        while (!gQueue.empty() && !n) {
          Node *q = gQueue.front();
          gQueue.pop_front();
          gQueueLen--;
          if (q->claimed.exchange(1) == 0) n = q;
          else Release(q);   // taken back by the node that handed it off
        }
        if (n) busy++;
      }
      if (!n) {
        size_t i = next++;
        if (i < tasks.size()) {
          if (done[i].load()) continue;
          tops[i] = std::make_unique<Node>();
          n = tops[i].get();
          n->top = i;
          n->st = std::make_unique<SearchState>(*tasks[i].st);
          n->refs = 1;
          n->sai = std::make_unique<LifeStableState>(tasks[i].sai);
          n->claimed = 1;
          busy++;
        } else {
          next = tasks.size();
          if (busy.load() == 0 && gQueueLen.load() == 0) return;
          gIdle++;
          std::this_thread::sleep_for(std::chrono::microseconds(20));
          gIdle--;
          continue;
        }
      }
      bool isTop = n->top >= 0;
      RunNode(n);
      if (!isTop) Release(n);   // the queue's reference (the Marker keeps one)
      busy--;
    }
  };
  // Same stack as the main thread (16 MB in the Makefile): the search recurses deeply.
  std::function<void()> body = worker;
  auto trampoline = [](void *p) -> void * { (*(std::function<void()> *)p)(); return nullptr; };
  std::vector<pthread_t> pool(threads);
  pthread_attr_t attr;
  pthread_attr_init(&attr);
  pthread_attr_setstacksize(&attr, 0x1000000);
  for (unsigned k = 0; k < threads; k++)
    if (pthread_create(&pool[k], &attr, trampoline, &body) != 0) { std::cerr << "cannot start thread" << std::endl; exit(1); }
  pthread_attr_destroy(&attr);

  // Main thread: print finished tasks' output in order, save the resume file now and then.
  size_t printed = 0;
  auto lastResume = std::chrono::steady_clock::now();
  size_t doneAtLastResume = gTasksDone;
  auto flushPrinted = [&]() {
    while (printed < tasks.size() && done[printed].load()) {
      std::cout << tasks[printed].out << std::flush;
      printed++;
    }
  };
  for (;;) {
    bool all = true;
    for (size_t i = printed; i < tasks.size() && all; i++) all = done[i].load();
    flushPrinted();
    if (all || gInterrupted) break;
    std::this_thread::sleep_for(std::chrono::milliseconds(200));
    auto now = std::chrono::steady_clock::now();
    if (params.maxTime > 0 && now - gStartTime > std::chrono::seconds(params.maxTime)) {
      std::cerr << "max-time reached" << std::endl;
      gInterrupted = 1;
    }
    if (now - lastResume > std::chrono::seconds(60) && gTasksDone != doneAtLastResume) {
      WriteResume(resumePath, hash, tasks, done);
      lastResume = now;
      doneAtLastResume = gTasksDone;
    }
  }
  for (auto &th : pool) pthread_join(th, nullptr);
  flushPrinted();
  if (gHandoffs)
    std::cerr << "dynamic split: " << gHandoffs.load() << " branches handed off, " << gSteals.load() << " taken by other threads" << std::endl;
  interrupted = gInterrupted;
  if (interrupted)
    WriteResume(resumePath, hash, tasks, done);
  else
    std::remove(resumePath.c_str());

  std::vector<Solution> all;
  for (size_t i = 0; i < tasks.size(); i++)
    if (done[i].load())
      all.insert(all.end(), tasks[i].sols.begin(), tasks[i].sols.end());
  return all;
}

static std::string OutputPath(const std::string &results, const std::string &suffix) {
  std::string path = results;
  if (path.size() > 12 && path.compare(path.size() - 12, 12, "-results.rle") == 0)
    path.resize(path.size() - 12);
  else if (path.size() > 4 && path.compare(path.size() - 4, 4, ".rle") == 0)
    path.resize(path.size() - 4);
  return path + suffix;
}

// Same 70x70 tiles, 8 per row, as PrintSummary, in a multistate rule. stateAt(i, x, y)
// is the RLE letter of cell (x, y) of result i ('.' = 0, 'A' = 1, ...).
static void WriteMultistateFile(const std::string &path, const std::string &rule, const std::vector<Solution> &pats,
                                const std::string &note, const std::function<char(size_t, int, int)> &stateAt) {
  const unsigned spacing = 70;
  std::ostringstream body;
  unsigned rows = (pats.size() + 7) / 8;
  std::string line;
  auto emit = [&](char c, unsigned n) {
    if (!n) return;
    std::string tok = (n > 1 ? std::to_string(n) : "") + c;
    if (line.size() + tok.size() > 70) { body << line << "\n"; line.clear(); }
    line += tok;
  };
  unsigned pendingRows = 0;
  for (unsigned r = 0; r < rows; r++) {
    for (unsigned j = 0; j < spacing; j++) {
      char cur = 0; unsigned run = 0;
      std::vector<std::pair<char, unsigned>> runs;
      for (unsigned k = 0; k < 8; k++) {
        size_t idx = r * 8 + k;
        for (unsigned i = 0; i < spacing; i++) {
          char c = '.';
          if (idx < pats.size() && i < N && j < 64) {
            int x = (int)i - (int)N / 2, y = (int)j - 32;
            c = stateAt(idx, x, y);
          }
          if (c == cur) run++; else { if (run) runs.push_back({cur, run}); cur = c; run = 1; }
        }
      }
      if (run) runs.push_back({cur, run});
      if (!runs.empty() && runs.back().first == '.') runs.pop_back();
      if (runs.empty()) { pendingRows++; continue; }
      if (pendingRows) { emit('$', pendingRows); pendingRows = 0; }
      for (auto [c, n] : runs) emit(c, n);
      pendingRows = 1;
    }
  }
  emit('!', 1);
  body << line << "\n";
  std::string tmp = path + ".tmp";
  {
    std::ofstream f(tmp);
    f << "#C " << pats.size() << " solution(s), " << note << "\n";
    f << "x = 0, y = 0, rule = " << rule << "\n" << body.str();
  }
  std::rename(tmp.c_str(), path.c_str());
}

static void WriteDistinct(SearchParams &params, std::vector<Solution> &allSolutions, bool print, const std::string &state) {
  if (!params.distinctResults || allSolutions.empty())
    return;
  std::string note;
  auto distinct = DistinctSolutions(params, allSolutions, note);
  note += ", " + state;
  std::string path = OutputPath(params.outputFile, "-distinct.rle");
  WriteResultsFile(path, distinct, note);
  std::cerr << "distinct: " << note << ", written to " << path << std::endl;
  if (params.historyOutput) {
    std::string hpath = OutputPath(params.outputFile, "-distinct-history.rle");
    LifeState active = params.startingState.state & ~params.stable.state;
    WriteMultistateFile(hpath, gIntRule.name + "History", distinct, note, [&](size_t i, int x, int y) {
      return !distinct[i].state.GetSafe(x, y) ? '.' : active.GetSafe(x, y) ? 'A' : 'C';
    });
  }
  if (params.investigatorOutput) {
    std::string inote;
    std::vector<Pins> pins;
    auto pinned = DistinctSolutions(params, allSolutions, inote, &pins);
    inote += ", " + state;
    std::string ipath = OutputPath(params.outputFile, "-distinct-investigator.rle");
    WriteMultistateFile(ipath, gIntRule.name + "Investigator", pinned, inote, [&](size_t i, int x, int y) {
      return pins[i].on.GetSafe(x, y) ? 'D' : pins[i].off.GetSafe(x, y) ? 'E' : pinned[i].state.GetSafe(x, y) ? 'A' : '.';
    });
    std::cerr << "investigator: " << inote << ", written to " << ipath << std::endl;
  }
  if (print && params.printSummary) {
    std::cout << "Distinct solutions: " << note << std::endl;
    PrintSummary(distinct);
  }
}

static void WarnCrudePrunes() {
  if (unsigned long n = gCrudePrunes.load())
    fprintf(stderr, "warning: %lu branches were dropped with no cell to branch on; solutions may be missing\n", n);
}

int main(int argc, char *argv[]) {
  std::string input;
  int cliThreads = -1, cliSplit = -1, cliMaxTime = -1;
  bool resume = false;
  for (int a = 1; a < argc; a++) {
    std::string arg = argv[a];
    if (arg == "--threads" && a + 1 < argc) cliThreads = atoi(argv[++a]);
    else if (arg == "--split-depth" && a + 1 < argc) cliSplit = atoi(argv[++a]);
    else if (arg == "--max-time" && a + 1 < argc) cliMaxTime = atoi(argv[++a]);
    else if (arg == "--resume") resume = true;
    else if (arg[0] == '-') {
      std::cerr << "usage: barint search.toml [--threads n] [--split-depth n] [--max-time s] [--resume]" << std::endl;
      return 1;
    } else input = arg;
  }
  if (input.empty()) {
    std::cerr << "usage: barint search.toml [--threads n] [--split-depth n] [--max-time s] [--resume]" << std::endl;
    return 1;
  }
  auto toml = toml::parse(input);
  SearchParams params = SearchParams::FromToml(toml);
  if (cliThreads >= 0) params.threads = cliThreads;
  if (cliSplit >= 0) params.splitDepth = cliSplit;
  if (cliMaxTime >= 0) params.maxTime = cliMaxTime;
  if (params.threads == 0) params.threads = std::max(2u, std::thread::hardware_concurrency()) - 1;   // all cores but one
  gSplitDepth = params.splitDepth;
  gDynamicSplit = params.dynamicSplit;
  std::string base = input;
  if (base.size() > 5 && base.compare(base.size() - 5, 5, ".toml") == 0)
    base.resize(base.size() - 5);
  if (params.outputFile.empty())   // default: next to the input, <input>-results.rle
    params.outputFile = base + "-results.rle";
  std::cerr << "Results are written to " << params.outputFile << " as they are found" << std::endl;

  if (params.maxCellActiveWindowGens != -1 &&
  (unsigned)params.maxCellActiveWindowGens > maxCellActiveWindowGens) {
    std::cout << "max-cell-active-window is higher than allowed by the hardcoded value!" << std::endl; exit(1);
  }
  if (params.maxCellActiveStreakGens != -1 &&
  (unsigned)params.maxCellActiveStreakGens > maxCellActiveStreakGens) {
    std::cout << "max-cell-active-streak is higher than allowed by the hardcoded value!" << std::endl; exit(1);
  }

  gResultsPath = &params.outputFile;
  std::signal(SIGINT, OnInterrupt);
  if (params.metasearch) {
    MetaSearch(params);
  } else {
    std::vector<Solution> allSolutions;
    LifeStableState stableAtInteraction;

    std::set<std::string> seenRotors;
    if(params.reportOscillators) {
      for (auto r : ReadRotors(params.knownrotorsFile))
      seenRotors.insert(r);
    }

    std::string resumePath = base + ".resume";
    if (params.reportOscillators) {
      // seenRotors is shared across the tree: no task split
      if (params.threads > 1) std::cerr << "report-oscillators: running on one thread" << std::endl;
      SearchState search(params, allSolutions, seenRotors, stableAtInteraction);
      ResetProgress();
      search.SearchStep();
    } else {
      std::ifstream tf(input);
      std::string text((std::istreambuf_iterator<char>(tf)), std::istreambuf_iterator<char>());
      bool interrupted = false;
      allSolutions = RunTasks(params, seenRotors, params.threads, resumePath, resume,
                              InputHash(text, params.splitDepth), interrupted);
      if (interrupted) {
        WarnCrudePrunes();
        WriteResultsFile(params.outputFile, allSolutions, "search interrupted (finished tasks only)");
        WriteDistinct(params, allSolutions, false, "search interrupted");
        fprintf(stderr, "interrupted: %zu solutions from %zu finished tasks written to %s; continue with --resume (%s)\n",
                allSolutions.size(), gTasksDone.load(), params.outputFile.c_str(), resumePath.c_str());
        return 130;
      }
    }
    WarnCrudePrunes();
    if (gInterrupted) {
      WriteResultsFile(params.outputFile, allSolutions, "search interrupted");
      fprintf(stderr, "interrupted: %zu solutions written to %s\n", allSolutions.size(), params.outputFile.c_str());
      return 130;
    }
    fprintf(stderr, "progress: %.4f%%, %lu nodes, %zu solutions, search complete\n", 100.0 * gProgressDone.load(), gNodes.n.load(), allSolutions.size());
    WriteResultsFile(params.outputFile, allSolutions, "search complete");
    WriteDistinct(params, allSolutions, true, "search complete");

    if (params.printSummary) {
      std::cout << "All solutions:" << std::endl;
      PrintSummary(allSolutions);

      if(params.trimResults) {
        std::cout << "Unique perturbations:" << std::endl;
        auto trimmed = TrimSolutions(params, allSolutions);
        PrintSummary(trimmed);
        allSolutions = trimmed;
      }

      if(!params.filters.empty()) {
        std::vector<Solution> filtered;
        for (auto &s : allSolutions) {
          if (PassesFilters(params, s))
            filtered.push_back(s);
        }
        std::cout << "Filtered:" << std::endl;
        PrintSummary(filtered);
      }
    }
  }
}
