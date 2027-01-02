#pragma once

#include "toml/toml.hpp"

#include "LifeAPI.h"
#include "LifeHistoryState.hpp"
#include "LifeUnknownState.hpp"
#include "LifeStableState.hpp"
#include "Parsing.hpp"
#include "Symmetry.hpp"

// Symmetric searches: sets up gSym for the drawn pattern (coordinates as drawn,
// all in 0..63), adds the images of what is drawn if a centre is given, and
// returns twice the centre. Without a centre the drawing must be symmetric about
// the middle of its bounding box.
inline std::pair<int, int> ApplySymmetry(LifeHistoryState &pat, const std::string &name, const std::vector<double> &centre) {
  auto fail = [](const std::string &why) { std::cerr << "symmetry: " << why << std::endl; exit(1); };
  LifeState *layers[4] = {&pat.state, &pat.history, &pat.marked, &pat.original};
  auto maskAt = [&](int x, int y) {
    unsigned m = 0;
    for (int k = 0; k < 4; k++) m |= (unsigned)layers[k]->Get(x, y) << k;
    return m;
  };
  std::map<std::pair<int, int>, unsigned> cells;   // plane coordinates
  int x0 = 64, y0 = 64, x1 = -1, y1 = -1;
  for (int x = 0; x < 64; x++)
    for (int y = 0; y < 64; y++)
      if (unsigned m = maskAt(x, y)) {
        cells[{x, y}] = m;
        x0 = std::min(x0, x); x1 = std::max(x1, x); y0 = std::min(y0, y); y1 = std::max(y1, y);
      }
  if (cells.empty()) fail("empty pattern");
  std::pair<int, int> c2 = {x0 + x1, y0 + y1};
  if (!centre.empty()) {
    if (centre.size() != 2) fail("symmetry-center takes two numbers");
    c2 = {(int)std::lround(2 * centre[0]), (int)std::lround(2 * centre[1])};
    if (c2.first != 2 * centre[0] || c2.second != 2 * centre[1]) fail("symmetry-center must be whole or half");
  }
  std::string err = gSym.Setup(name, c2.first, c2.second);
  if (!err.empty())
    fail(err + (centre.empty() ? " (centre taken from the bounding box)" : ""));

  auto drawn = cells;
  for (auto &[p, m] : drawn)
    for (auto &[t, off] : gSym.maps) {
      auto [tx, ty] = TransformCell(t, p.first, p.second);
      std::pair<int, int> q = {tx + off.first, ty + off.second};
      auto [it, isNew] = cells.insert({q, m});
      auto at = [](std::pair<int, int> c) { return "(" + std::to_string(c.first) + "," + std::to_string(c.second) + ")"; };
      if (isNew && centre.empty())
        fail("the pattern is not symmetric about the middle of its bounding box: " + at(p) + " has no image at " + at(q) +
             "; set symmetry-center to have images added");
      if (it->second != m)
        fail("cells " + at(p) + " and " + at(q) + " are images of each other but drawn in different states");
      x0 = std::min(x0, q.first); x1 = std::max(x1, q.first); y0 = std::min(y0, q.second); y1 = std::max(y1, q.second);
    }
  if (x1 - x0 >= 64 || y1 - y0 >= 64) fail("the pattern with its images does not fit in 64x64");
  for (auto &[p, m] : cells)
    for (int k = 0; k < 4; k++)
      layers[k]->Set(p.first & 63, p.second & 63, m >> k & 1);
  std::cerr << "symmetry " << name << " about (" << c2.first / 2.0 << ", " << c2.second / 2.0 << ")";
  if (cells.size() > drawn.size()) std::cerr << ", " << cells.size() - drawn.size() << " cells added";
  std::cerr << std::endl;
  return c2;
}

enum class FilterType {
  EXACT,
  EVER
};

struct Filter {
  LifeState mask;
  LifeState state;
  unsigned gen;
  FilterType type;
};

struct Forbidden {
  LifeState mask;
  LifeState state;
};

struct SearchParams {
public:
  unsigned minFirstActiveGen;
  unsigned maxFirstActiveGen;
  unsigned minActiveWindowGens;
  unsigned maxActiveWindowGens;
  unsigned minStableInterval;

  // unsigned maxStablePop;
  // std::pair<unsigned, unsigned> stableBounds;

  int maxActiveCells;
  int maxActiveFootprint;
  int maxActiveTrail;
  int maxComponentActiveCells;
  std::pair<int, int> activeBounds;

  int maxEverActiveCells;
  std::pair<int, int> everActiveBounds;
  int maxComponentEverActiveCells;
  std::pair<int, int> componentEverActiveBounds;

  int changesGrace;
  int maxChanges;
  std::pair<int, int> changesBounds;
  int maxComponentChanges;
  std::pair<int, int> componentChangesBounds;

  bool usesChanges;

  int maxCellActiveWindowGens;
  int maxCellActiveStreakGens;

  int maxCellStationaryDistance;
  int maxCellStationaryStreakGens;

  LifeUnknownState startingState;
  LifeStableState stable;
  LifeState stator;
  LifeState exempt;
  bool hasStator;

  bool hasFilter;
  std::vector<Filter> filters;

  bool hasForbidden;
  std::vector<Forbidden> forbiddens;

  bool metasearch;
  unsigned metasearchRounds;
  unsigned minMetaFirstActiveGen;
  unsigned maxMetaFirstActiveGen;

  bool stabiliseResults;
  unsigned stabiliseResultsTimeout;
  bool minimiseResults;
  bool trimResults;
  unsigned minTrimHashes;
  bool reportOscillators;
  unsigned reportOscillatorsMinPeriod;
  std::string knownrotorsFile;
  bool continueAfterSuccess;
  bool requireEscape;
  bool printSummary;
  bool pipeResults;
  std::string outputFile;
  bool distinctResults;
  bool distinctByReaction;
  bool historyOutput;
  bool investigatorOutput;
  unsigned threads;
  unsigned splitDepth;
  unsigned maxTime;
  bool dynamicSplit;

  bool debug;
  bool hasOracle;
  LifeStableState oracle;

  static SearchParams FromToml(toml::value &toml);
};

SearchParams SearchParams::FromToml(toml::value &toml) {
  SearchParams params;

  {
    std::string rule = toml::find_or<std::string>(toml, "rule", "B3/S23");
    std::string err;
    bool unsafeSurvival = toml::find_or(toml, "unsafe-allow-unrepresented-survival", false);
    if (!IntRuleSetup(rule, err, unsafeSurvival)) {
      std::cerr << "Bad rule '" << rule << "': " << err << std::endl;
      exit(1);
    }
    std::cout << "Rule: " << gIntRule.name << (gIntRule.isLife ? " (Life)" : "") << std::endl;
  }

  std::vector<int> firstRange = toml::find_or<std::vector<int>>(toml, "first-active-range", {0, 100});
  params.minFirstActiveGen = firstRange[0];
  params.maxFirstActiveGen = firstRange[1];

  std::vector<int> windowRange = toml::find_or<std::vector<int>>(toml, "active-window-range", {0, 100});
  params.minActiveWindowGens = windowRange[0];
  params.maxActiveWindowGens = windowRange[1];

  params.minStableInterval = toml::find_or(toml, "min-stable-interval", 4);

  params.maxActiveCells = toml::find_or(toml, "max-active-cells", -1);
  params.maxActiveFootprint = toml::find_or(toml, "max-active-footprint", -1);
  params.maxActiveTrail = toml::find_or(toml, "max-active-trail", -1);
  params.maxComponentActiveCells = toml::find_or(toml, "max-component-active-cells", -1);
  std::vector<int> activeBounds = toml::find_or<std::vector<int>>(toml, "active-bounds", {-1, -1});
  params.activeBounds.first = activeBounds[0];
  params.activeBounds.second = activeBounds[1];

  params.maxEverActiveCells = toml::find_or(toml, "max-ever-active-cells", -1);
  std::vector<int> everActiveBounds = toml::find_or<std::vector<int>>(toml, "ever-active-bounds", {-1, -1});
  params.everActiveBounds.first = everActiveBounds[0];
  params.everActiveBounds.second = everActiveBounds[1];
  params.maxComponentEverActiveCells = toml::find_or(toml, "max-component-ever-active", -1);
  std::vector<int> componentEverActiveBounds = toml::find_or<std::vector<int>>(toml, "component-ever-active-bounds", {-1, -1});
  params.componentEverActiveBounds.first = componentEverActiveBounds[0];
  params.componentEverActiveBounds.second = componentEverActiveBounds[1];

  params.maxCellActiveWindowGens = toml::find_or(toml, "max-cell-active-window", -1);
  params.maxCellActiveStreakGens = toml::find_or(toml, "max-cell-active-streak", -1);

  params.changesGrace = toml::find_or(toml, "changes-grace", 0);
  params.maxChanges = toml::find_or(toml, "max-changes", -1);
  std::vector<int> changesBounds = toml::find_or<std::vector<int>>(toml, "changes-bounds", {-1, -1});
  params.changesBounds.first = changesBounds[0];
  params.changesBounds.second = changesBounds[1];
  params.maxComponentChanges = toml::find_or(toml, "max-component-changes", -1);
  std::vector<int> componentChangesBounds = toml::find_or<std::vector<int>>(toml, "component-changes-bounds", {-1, -1});
  params.componentChangesBounds.first = componentChangesBounds[0];
  params.componentChangesBounds.second = componentChangesBounds[1];

  params.maxCellStationaryDistance = toml::find_or(toml, "max-cell-stationary-distance", -1);

  params.usesChanges = params.maxChanges != -1 ||
                       params.changesBounds.first != -1 ||
                       params.maxComponentChanges != -1 ||
                       params.componentChangesBounds.first != -1 ||
                       params.maxCellStationaryDistance != -1 ||
                       params.maxCellStationaryStreakGens != -1;

  params.stabiliseResults = toml::find_or(toml, "stabilise-results", true);
  params.stabiliseResultsTimeout = toml::find_or(toml, "stabilise-results-timeout", 3);
  params.minimiseResults = toml::find_or(toml, "minimise-results", false);

  params.trimResults = toml::find_or(toml, "trim-results", true);
  params.minTrimHashes = toml::find_or(toml, "min-trim-hashes", 5);

  params.reportOscillators = toml::find_or(toml, "report-oscillators", false);
  params.reportOscillatorsMinPeriod = toml::find_or(toml, "report-oscillators-min-period", 5);
  params.knownrotorsFile = toml::find_or(toml, "knownrotors-file", "knownrotors");
  params.continueAfterSuccess = toml::find_or(toml, "continue-after-success", false);
  params.requireEscape = toml::find_or(toml, "require-escape", false);
  params.printSummary = toml::find_or(toml, "print-summary", true);

  params.pipeResults = toml::find_or(toml, "pipe-results", false);
  if(params.pipeResults) {
    params.stabiliseResults = true;
    params.stabiliseResultsTimeout = 1;
    params.minimiseResults = false;
    params.printSummary = false;
  }
  params.outputFile = toml::find_or(toml, "output-file", "");
  params.distinctResults = toml::find_or(toml, "distinct-results", true);
  params.distinctByReaction = toml::find_or(toml, "distinct-by-reaction", true);
  params.historyOutput = toml::find_or(toml, "history-output", false);
  params.investigatorOutput = toml::find_or(toml, "investigator-output", false);
  params.threads = toml::find_or(toml, "threads", 0);
  params.splitDepth = toml::find_or(toml, "split-depth", 10);
  params.maxTime = toml::find_or(toml, "max-time", 0);
  params.dynamicSplit = toml::find_or(toml, "dynamic-split", true);

  std::string rle = toml::find<std::string>(toml, "pattern");
  LifeHistoryState pat = LifeHistoryState::ParseWHeader(rle);

  std::vector<int> patternCenterVec = toml::find_or<std::vector<int>>(toml, "pattern-center", {-1, -1});
  std::pair<int, int> patternShift;
  std::string symmetry = toml::find_or<std::string>(toml, "symmetry", "C1");
  std::pair<int, int> symCentre2;
  if (symmetry != "C1") {
    std::vector<double> c;
    if (toml.contains("symmetry-center"))
      for (auto &v : toml::find<std::vector<toml::value>>(toml, "symmetry-center"))
        c.push_back(v.is_integer() ? (double)v.as_integer() : v.as_floating());
    symCentre2 = ApplySymmetry(pat, symmetry, c);
  }
  if (patternCenterVec[0] != -1) {
    patternShift = {-patternCenterVec[0], -patternCenterVec[1]};
  } else if (symmetry != "C1") {   // the centre goes to the middle of the result tiles
    patternShift = {-(symCentre2.first >> 1), -(symCentre2.second >> 1)};
  } else {
    auto wh = (pat.state | pat.history).WidthHeight();
    patternShift = {-wh.first, -wh.second};
  }
  pat.Move(patternShift);
  if (symmetry != "C1")
    gSym.Setup(symmetry, symCentre2.first + 2 * patternShift.first, symCentre2.second + 2 * patternShift.second);

  params.stable.state = pat.marked | pat.original;
  params.stable.unknown = pat.history;

  if (toml::find_or(toml, "exempt-existing", true)) {
    params.exempt = (pat.marked | pat.original).ZOI() & ~pat.original;
  }

  params.startingState.state = pat.state;
  params.startingState.unknown = pat.history;
  params.startingState.unknownStable = pat.history;

  // This needs to be done in this order first, because the counts/options start at all 0
  params.stable.SynchroniseStateKnown();
  params.stable.Propagate();
  params.startingState.TransferStable(params.stable);

  params.stator = pat.original;
  params.hasStator = !params.stator.IsEmpty();

  if(toml.contains("filter")) {
    params.hasFilter = true;

    auto filters = toml::find<std::vector<toml::value>>(toml, "filter");
    for(auto &f : filters) {
      std::string rle = toml::find_or<std::string>(f, "filter", "");
      std::vector<int> filterCenterVec = toml::find_or<std::vector<int>>(f, "filter-pos", {0, 0});
      LifeHistoryState pat = LifeHistoryState::ParseWHeader(rle);
      unsigned filterGen = toml::find_or(f, "filter-gen", -1);

      FilterType filterType;
      std::string filterTypeStr = toml::find_or<std::string>(f, "filter-type", "EVER");
      if (filterTypeStr == "EXACT") {
        filterType = FilterType::EXACT;
      }
      if (filterTypeStr == "EVER") {
        filterType = FilterType::EVER;
      }

      pat.Move(filterCenterVec[0], filterCenterVec[1]);

      params.filters.push_back({pat.marked, pat.state, filterGen, filterType});
    }
  } else {
    params.hasFilter = false;
  }

  if(toml.contains("forbidden")) {
    params.hasForbidden = true;

    auto forbiddens = toml::find<std::vector<toml::value>>(toml, "forbidden");
    for(auto &f : forbiddens) {
      std::string rle = toml::find_or<std::string>(f, "forbidden", "");
      std::vector<int> forbiddenCenterVec =
        toml::find_or<std::vector<int>>(f, "forbidden-pos", {0, 0});
      LifeHistoryState pat = LifeHistoryState::ParseWHeader(rle);

      pat.Move(forbiddenCenterVec[0], forbiddenCenterVec[1]);

      params.forbiddens.push_back({pat.marked, pat.state});
    }
  } else {
    params.hasForbidden = false;
  }

  params.metasearch = toml::find_or(toml, "metasearch", false);
  params.metasearchRounds = toml::find_or(toml, "metasearch-rounds", 5);
  std::vector<unsigned> metaFirstRange = toml::find_or<std::vector<unsigned>>(toml, "meta-first-active-range", {params.minFirstActiveGen, params.maxFirstActiveGen});
  params.minMetaFirstActiveGen = metaFirstRange[0];
  params.maxMetaFirstActiveGen = metaFirstRange[1];

  params.debug = toml::find_or(toml, "debug", false);
  
  if (toml.contains("oracle")) {
    std::string oraclerle = toml::find<std::string>(toml, "oracle");
    LifeHistoryState oracle = LifeHistoryState::ParseWHeader(oraclerle);

    std::vector<int> oracleCenterVec = toml::find_or<std::vector<int>>(toml, "oracle-center", {0, 0});
    std::pair<int, int> oracleCenter = {-oracleCenterVec[0], -oracleCenterVec[1]};
    oracle.Move(oracleCenter);

    params.hasOracle = true;
    params.oracle = LifeStableState();
    params.oracle.state = (oracle.state & oracle.marked) | oracle.original;
    params.oracle.Propagate();
  } else {
    params.hasOracle = false;
  }

  return params;
}
