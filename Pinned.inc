// Pinned results (barint, investigator-output). A result without a still-life
// completion is made to work in <rule>Investigator: undecided cells are OFF and
// every cell the rule would then change is pinned (eternal ON = state 4,
// eternal OFF = state 5; Golly superalgo.cpp: both never change and count as
// plain ON / OFF). A cell the reaction itself changes can't be pinned; if such
// a cell isn't stable, the fewest possible undecided cells are turned ON to
// support it (ties: fewest pins). Included by Distinct.inc.

struct Pins {
  LifeState on, off;
  void Apply(LifeState &s) const { s = (s | on) & ~off; }
  unsigned Count() const { return on.GetPop() + off.GetPop(); }
};

static LifeState StableBackground(const Solution &s) { return s.stable.state | s.completed; }

static bool IsStillLife(const LifeState &s) {
  LifeState n = s;
  n.Step();
  return n == s;
}

struct PinSearch {
  LifeState everOn, everOff;   // values each cell takes in the reaction, where known
  unsigned long nodes = 0;
  bool found = false;
  LifeState bestStill;
  Pins best;

  // Turn on exactly `left` more of the cells in `unknown`.
  void Run(const LifeState &still, LifeState unknown, unsigned left) {
    if (++nodes > 200000) return;
    LifeState next = still;
    next.Step();
    LifeState changed = next ^ still;
    LifeState bad = changed & ((still & everOff) | (~still & everOn));
    if (bad.IsEmpty()) {
      Pins p{changed & still, changed & ~still};
      if (!found || p.Count() < best.Count()) { found = true; best = p; bestStill = still; }
      return;
    }
    if (!left) return;
    // only a cell in its 3x3 can repair a bad cell
    LifeState options = LifeState::Cell(bad.FirstOn()).ZOI() & unknown;
    for (auto cell = options.FirstOn(); cell.first != -1; options.Erase(cell), cell = options.FirstOn()) {
      unknown.Erase(cell);     // later branches leave it OFF
      LifeState with = still;
      with.Set(cell);
      Run(with, unknown, left - 1);
    }
  }
};

// Sets s.state and pins; false if no working choice was found (s unchanged).
static bool PinSolution(const SearchParams &params, Solution &s, Pins &pins) {
  const unsigned T = s.recoveryGen + params.minStableInterval;
  std::vector<LifeUnknownState> run{params.startingState};
  run[0].TransferStable(s.stable);
  for (unsigned g = 0; g < T; g++)
    run.push_back(run.back().StepMaintaining(s.stable));

  PinSearch search;
  for (auto &r : run) {
    search.everOn |= r.state & ~r.unknown;
    search.everOff |= ~r.state & ~r.unknown;
  }
  for (unsigned extra = 0; extra <= 8 && !search.found && search.nodes <= 200000; extra++)
    search.Run(s.stable.state, s.stable.unknown, extra);
  if (!search.found)
    return false;

  // The pinned pattern must evolve as the search's own run did.
  LifeState active = params.startingState.state & ~params.stable.state;
  LifeState startingOff = params.stable.state & ~params.startingState.state;
  LifeState world = (search.bestStill | active) & ~startingOff;
  const LifeState start = world;
  for (unsigned g = 0; g <= T; g++) {
    if (!((world ^ run[g].state) & ~run[g].unknown).IsEmpty() ||
        !((world ^ search.bestStill) & run[g].unknownStable).IsEmpty())
      return false;
    world.Step();
    search.best.Apply(world);
  }
  s.state = start;
  pins = search.best;
  return true;
}
