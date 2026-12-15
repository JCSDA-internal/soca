/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

// Unit tests of the ice column kernel of the sea-ice post-processing.

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "eckit/testing/Test.h"
#include "eckit/types/FloatCompare.h"

#include "oops/util/Logger.h"

#include "soca/PostProcess/IceColumn.h"

using soca::icecolumn::Column;
using soca::icecolumn::Config;
using soca::icecolumn::NewIceRule;
using soca::icecolumn::Tracer;
namespace ic = soca::icecolumn;

namespace {

// Tolerance of every "returns to" and "equals" comparison below, in the units of
// the compared quantity (concentration, m of ice or snow per cell area) or
// relative for energy. It is rounding error only: the rules themselves are exact.
const double kTol = 1.0e-12;

bool near(double a, double b, double tol = kTol) {
  return eckit::types::is_approximately_equal(a, b, tol);
}

// -----------------------------------------------------------------------------
// A production-like set-up: 5 categories, 7 ice layers, 1 snow layer, all tracers.

const std::vector<std::string> kNames = {
  "Tsfcn", "iage", "alvl", "vlvl", "apnd", "hpnd", "ipnd",
  "sice001", "qice001", "sice002", "qice002", "sice003", "qice003", "sice004", "qice004",
  "sice005", "qice005", "sice006", "qice006", "sice007", "qice007",
  "qsno001", "smice001", "smliq001", "rhos001", "rsnw001"};
const int kNcat = 5;
const double kTf = -1.9;                    // freezing temperature of the test cells
const double kNoSnow = -ic::rhos * ic::Lfresh;

struct Setup {
  Config cfg;
  std::vector<Tracer> tracers;
  size_t index(const std::string & name) const {
    for (size_t t = 0; t < tracers.size(); ++t) if (tracers[t].name == name) return t;
    throw std::logic_error("no tracer " + name);
  }
};

Setup makeSetup() {
  Setup s;
  s.cfg.bounds = ic::ciceCategoryBounds(kNcat);
  s.tracers = ic::makeTracers(kNames);
  s.tracers[s.index("smice001")].emptyValue = 330.0;      // as in the production restart
  s.tracers[s.index("rhos001")].emptyValue = 100.0;
  s.tracers[s.index("rsnw001")].emptyValue = 100.0;
  s.cfg.check();
  return s;
}

Column openWater(const Setup & s, double Tf = kTf) {
  Column c;
  c.aicen = c.vicen = c.vsnon = std::vector<double>(kNcat, 0.0);
  for (const Tracer & t : s.tracers) {
    const bool isTsfc = t.newIceRule == NewIceRule::surfaceTemperature;
    c.tracers.emplace_back(kNcat, isTsfc ? Tf : t.emptyValue);
  }
  return c;
}

// Puts ice with a recognisable, valid tracer state in category n (0-based).
void setIce(const Setup & s, Column & c, int n, double area, double thickness,
            double snowDepth, double variant = 0.0) {
  c.aicen[n] = area;
  c.vicen[n] = area * thickness;
  c.vsnon[n] = area * snowDepth;
  const double T = -5.0 - n - variant;
  for (size_t t = 0; t < s.tracers.size(); ++t) {
    const std::string & name = s.tracers[t].name;
    double & x = c.tracers[t][n];
    if (name == "Tsfcn") x = T;
    else if (name == "iage") x = 1.0e6 * (n + 1) + variant;
    else if (name == "alvl") x = 0.6 + 0.01 * n;
    else if (name == "vlvl") x = 0.5 + 0.01 * n;
    else if (name == "apnd") x = 0.1;
    else if (name == "hpnd") x = 0.05;
    else if (name == "ipnd") x = 0.01;
    else if (name.compare(0, 4, "sice") == 0) x = 4.0 + 0.1 * t;
    else if (name.compare(0, 4, "qice") == 0) x = ic::enthalpyMush(T, 4.0 + 0.1 * (t - 1));
    else if (name == "qsno001") x = snowDepth > 0.0 ? ic::snowEnthalpy(T) : kNoSnow;
    else if (name == "smice001") x = 330.0 + n;
    else if (name == "smliq001") x = 2.0;
    else if (name == "rhos001") x = 250.0;
    else if (name == "rsnw001") x = 180.0;
  }
}

Column randomColumn(const Setup & s, std::mt19937 & rng) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  Column c = openWater(s, u(rng) < 0.8 ? -1.7 - 0.5 * u(rng) : -0.3);
  std::vector<double> share(kNcat, 0.0);
  for (double & x : share) x = u(rng) < 0.5 ? 0.02 + u(rng) : 0.0;
  const double sum = std::accumulate(share.begin(), share.end(), 0.0);
  const double roll = u(rng);
  const double total = roll < 0.1 ? 1.0 : (roll < 0.3 ? 0.01 * u(rng) + 1.0e-3 : u(rng));
  for (int n = 0; n < kNcat; ++n) {
    if (share[n] == 0.0) continue;
    const double lo = s.cfg.bounds[n], hi = n + 1 < kNcat ? s.cfg.bounds[n + 1] : 12.0;
    const double h = lo + (0.02 + 0.96 * u(rng)) * (hi - lo);
    setIce(s, c, n, total * share[n] / sum, h, u(rng) < 0.7 ? 0.3 * u(rng) * h : 0.0, u(rng));
  }
  return c;
}

double sum(const std::vector<double> & v) { return std::accumulate(v.begin(), v.end(), 0.0); }

// Ice energy per cell area (J m-2).
double energy(const Setup & s, const Column & c) {
  double e = 0.0;
  for (int k = 1; k <= 7; ++k) {
    const std::vector<double> & q = c.tracers[s.index("qice00" + std::to_string(k))];
    for (int n = 0; n < kNcat; ++n) e += q[n] * c.vicen[n] / 7.0;
  }
  return e;
}

bool sameCategory(const Column & a, const Column & b, int n) {
  if (a.aicen[n] != b.aicen[n] || a.vicen[n] != b.vicen[n] || a.vsnon[n] != b.vsnon[n]) {
    return false;
  }
  for (size_t t = 0; t < a.tracers.size(); ++t) {
    if (a.tracers[t][n] != b.tracers[t][n]) return false;
  }
  return true;
}

bool same(const Column & a, const Column & b) {
  for (int n = 0; n < kNcat; ++n) if (!sameCategory(a, b, n)) return false;
  return true;
}

// Same bulk state to rounding: area, ice, snow and ice energy of every category.
bool sameBulk(const Setup & s, const Column & a, const Column & b, double tol = kTol) {
  for (int n = 0; n < kNcat; ++n) {
    if (!near(a.aicen[n], b.aicen[n], tol) || !near(a.vicen[n], b.vicen[n], tol)
        || !near(a.vsnon[n], b.vsnon[n], tol)) return false;
  }
  return near(energy(s, a), energy(s, b), tol * std::fabs(energy(s, a)) + 1.0e-300);
}

// -----------------------------------------------------------------------------

CASE("Icepack formulas and category bounds") {
  const std::vector<double> b = ic::ciceCategoryBounds(5);
  const double expected[] = {0.0, 0.6445072, 1.3914335, 2.4701794, 4.5672879};
  for (int n = 0; n < 5; ++n) EXPECT(near(b[n], expected[n], 5.0e-8));
  EXPECT(std::isinf(b[5]));

  // Icepack 43ead56 (the model's column physics): icepack_salinity_profile and
  // icepack_enthalpy_mush, printed by a Fortran program built on its modules.
  // Rows: layer of 7, temperature (C), salinity (ppt), enthalpy (J m-3).
  const double ref[][4] = {
    {1, -1.8, 2.7346241415658046e-01, -3.0718914712431622e+08},
    {2, -1.8, 1.3545142186206514e+00, -2.9704912222155082e+08},
    {3, -1.8, 2.2689049362399745e+00, -2.8847234115589792e+08},
    {4, -1.8, 2.7961969999707410e+00, -2.8352645915914088e+08},
    {5, -1.8, 3.0530646302545925e+00, -2.8111709805633616e+08},
    {6, -1.8, 3.1618037912021819e+00, -2.8009714897030604e+08},
    {7, -1.8, 3.1968784800338250e+00, -2.7976815620905173e+08},
    {4, -0.5, 2.7961969999707410e+00, -2.1406768838622031e+08},
    {4, -2.1, 2.7961969999707410e+00, -2.8778582439076978e+08},
    {4, -7.0, 2.7961969999707410e+00, -3.1272912525099576e+08},
    {4, -8.0, 2.7961969999707410e+00, -3.1538317449413991e+08},
    {4, -30.0, 2.7961969999707410e+00, -3.6179525601639152e+08}};
  for (const auto & r : ref) {
    const double S = ic::newIceSalinity(static_cast<int>(r[0]), 7);
    EXPECT(near(S, r[2], 1.0e-14));
    EXPECT(near(ic::enthalpyMush(r[1], S), r[3], 1.0e-13 * std::fabs(r[3])));
  }
  EXPECT(ic::snowEnthalpy(0.0) == kNoSnow);
  EXPECT(near(ic::snowEnthalpy(-10.0), -330.0 * (3.34e5 + 21060.0), 1.0e-6));
}

CASE("tracer table and configuration checks") {
  const Setup s = makeSetup();
  EXPECT(s.tracers.size() == kNames.size());
  EXPECT(s.tracers[s.index("Tsfcn")].newIceRule == NewIceRule::surfaceTemperature);
  EXPECT(s.tracers[s.index("qice007")].newIceSalinity == ic::newIceSalinity(7, 7));
  EXPECT(s.tracers[s.index("sice001")].newIceValue == ic::newIceSalinity(1, 7));
  // an unknown restart variable is an error
  EXPECT_THROWS_AS(ic::makeTracers({"Tsfcn", "newtracer"}), std::invalid_argument);

  Config cfg = s.cfg;
  EXPECT_NO_THROW(cfg.check());
  cfg.newIceThickness = 0.7;            // not in category 1
  EXPECT_THROWS_AS(cfg.check(), std::invalid_argument);
  cfg = s.cfg;
  cfg.newIceSnowRatio = 0.3;            // above the snow limit
  EXPECT_THROWS_AS(cfg.check(), std::invalid_argument);
}

// The scan finds the empty-category values and refuses a restart it cannot trust.
CASE("restart scan") {
  const Setup s = makeSetup();
  std::vector<Tracer> tracers = ic::makeTracers(kNames);       // empty values not yet known
  Column c = openWater(s);
  setIce(s, c, 1, 0.3, 1.0, 0.0);                              // snow-free ice
  c.tracers[s.index("qsno001")][1] = -1.0e8;                   // its enthalpy in this "model"
  c.tracers[s.index("qsno001")][3] = -1.0e8;                   // also left in an empty category
  ic::RestartScan scan(tracers.size());
  scan.add(c, s.cfg);
  scan.add(openWater(s, -0.3), s.cfg);
  scan.finish(tracers);
  EXPECT(tracers[s.index("rsnw001")].emptyValue == 100.0);
  EXPECT(tracers[s.index("iage")].emptyValue == 0.0);
  EXPECT(tracers[s.index("qsno001")].emptyValue == 0.0);
  EXPECT(tracers[s.index("qsno001")].newIceValue == -1.0e8);

  // a model that keeps the snow-free enthalpy in every empty category
  std::vector<Tracer> tracers2 = ic::makeTracers(kNames);
  Column uniform = c;
  for (double & x : uniform.tracers[s.index("qsno001")]) x = -1.0e8;
  ic::RestartScan scan2(tracers2.size());
  scan2.add(uniform, s.cfg);
  scan2.finish(tracers2);
  EXPECT(tracers2[s.index("qsno001")].emptyValue == -1.0e8);

  Column bad = c;
  bad.tracers[s.index("iage")][0] = 7.0;                       // stale value, empty category
  ic::RestartScan stale(tracers.size());
  stale.add(c, s.cfg);
  stale.add(bad, s.cfg);
  EXPECT_THROWS_AS(stale.finish(tracers), std::runtime_error);
  bad = c;
  bad.vicen[1] = 0.3 * 2.0;                                    // 2 m of ice in category 2
  ic::RestartScan outside(tracers.size());
  outside.add(bad, s.cfg);
  EXPECT_THROWS_AS(outside.finish(tracers), std::runtime_error);
}

// Zero and sub-threshold increments leave the column exactly as it was.
CASE("zero and sub-threshold increments") {
  const Setup s = makeSetup();
  std::mt19937 rng(1);
  for (int i = 0; i < 2000; ++i) {
    const Column before = randomColumn(s, rng);
    for (double da : {0.0, 1.0e-6, -1.0e-6, 5.0e-7, -5.0e-7}) {
      Column c = before;
      EXPECT(!ic::applyIncrement(c, da, s.cfg, s.tracers));
      EXPECT(same(c, before));
    }
  }
}

// Random columns and increments: the result is valid, has the concentration asked
// for, removes the least volume, adds only thin ice, and leaves the rest alone.
void testRandomIncrements(const Setup & s, unsigned seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const double hmaxAdded = std::max(s.cfg.maxAddedIceThickness, s.cfg.bounds[1]);
  for (int i = 0; i < 20000; ++i) {
    const Column before = randomColumn(s, rng);
    EXPECT(ic::invalid(before, s.cfg, s.tracers).empty());
    const double da = (u(rng) < 0.5 ? -1.0 : 1.0) * std::pow(10.0, -5.0 * u(rng));
    Column c = before;
    const bool modified = ic::applyIncrement(c, da, s.cfg, s.tracers);
    const std::string problem = ic::invalid(c, s.cfg, s.tracers);
    EXPECT_MSG(problem.empty(), [&]() { oops::Log::error() << problem << std::endl; });

    const double a0 = sum(before.aicen), a1 = sum(c.aicen);
    double target = std::min(1.0, std::max(0.0, a0 + da));
    if (target < s.cfg.minConcentration) target = da < 0.0 ? 0.0 : a0;
    if (!modified) {
      EXPECT(same(c, before));
      EXPECT(near(a0, target, ic::puny));
      continue;
    }
    EXPECT(near(a1, target, ic::puny + kTol));       // puny: categories below it are emptied
    double Tf0 = ic::Tocnfrz;      // the cell's freezing temperature: Tsfcn of an empty category
    for (int n = kNcat - 1; n >= 0; --n) if (before.aicen[n] == 0.0) Tf0 = before.tracers[0][n];

    int changed = 0;
    double removedVolume = 0.0, leastVolume = 0.0, toRemove = a0 - a1;
    for (int n = 0; n < kNcat; ++n) {
      // nothing acts against the sign of the increment
      EXPECT(da < 0.0 ? c.aicen[n] <= before.aicen[n] : c.aicen[n] >= before.aicen[n]);
      if (before.aicen[n] > 0.0) {                   // thinnest-first removal, by hand
        const double part = std::min(before.aicen[n], std::max(toRemove, 0.0));
        leastVolume += part * before.vicen[n] / before.aicen[n];
        toRemove -= part;
      }
      removedVolume += before.vicen[n] - c.vicen[n];
      if (sameCategory(c, before, n)) continue;
      ++changed;
      if (before.aicen[n] > 0.0 && c.aicen[n] > 0.0) {
        // surviving ice: same thickness and snow depth, every tracer bit-identical
        EXPECT(near(c.vicen[n] / c.aicen[n], before.vicen[n] / before.aicen[n], 1.0e-11));
        EXPECT(near(c.vsnon[n] / c.aicen[n], before.vsnon[n] / before.aicen[n], 1.0e-11));
        for (size_t t = 0; t < c.tracers.size(); ++t) {
          EXPECT(c.tracers[t][n] == before.tracers[t][n]);
        }
      } else if (c.aicen[n] == 0.0) {                // emptied: the empty state
        for (size_t t = 0; t < c.tracers.size(); ++t) {
          const Tracer & tr = s.tracers[t];
          const bool isTsfc = tr.newIceRule == NewIceRule::surfaceTemperature;
          EXPECT(c.tracers[t][n] == (isTsfc ? Tf0 : tr.emptyValue));
        }
      } else {                                       // new ice, in category 1 only
        EXPECT(n == 0);
        EXPECT(near(c.vicen[0], c.aicen[0] * s.cfg.newIceThickness));
        EXPECT(c.vsnon[0] <= s.cfg.maxSnowRatio * c.vicen[0]);
        EXPECT(c.tracers[s.index("alvl")][0] == 1.0 && c.tracers[s.index("iage")][0] == 0.0);
        EXPECT(c.tracers[s.index("Tsfcn")][0] == std::min(Tf0, ic::Tocnfrz));
      }
    }
    if (da < 0.0) {
      // the volume removed is the least possible for that area (thinnest ice first)
      EXPECT(near(removedVolume, leastVolume, kTol + 12.0 * ic::puny));
    } else {
      EXPECT(changed == 1);                          // one category gains the area
      // added ice is thin: the extended category's thickness, or new ice
      EXPECT(-removedVolume <= (a1 - a0) * hmaxAdded * (1.0 + 1.0e-9) + kTol);
    }
  }
}

// +da then -da returns the column; -da then +da returns it when no category was
// emptied and the ice that shrank is ice that may be extended.
CASE("pairs of opposite increments") {
  const Setup s = makeSetup();
  std::mt19937 rng(3);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  int nUp = 0, nDown = 0, nDownOther = 0;
  double lost = 0.0, asked = 0.0;
  for (int i = 0; i < 20000; ++i) {
    const Column before = randomColumn(s, rng);
    const double a0 = sum(before.aicen);
    const double da = std::pow(10.0, -1.0 - 3.0 * u(rng));        // 1e-4 .. 0.1

    if (a0 + da <= 1.0) {                                         // +da then -da
      Column c = before;
      if (ic::applyIncrement(c, da, s.cfg, s.tracers)) {
        EXPECT(ic::applyIncrement(c, -da, s.cfg, s.tracers));
        EXPECT(sameBulk(s, c, before));
        ++nUp;
      }
    }
    if (a0 - da >= s.cfg.minConcentration) {                      // -da then +da
      Column c = before;
      EXPECT(ic::applyIncrement(c, -da, s.cfg, s.tracers));
      int n = 0;
      while (before.aicen[n] == 0.0) ++n;                         // the thinnest ice
      const bool reversible = c.aicen[n] > 0.0 && (n == 0
          || before.vicen[n] <= s.cfg.maxAddedIceThickness * before.aicen[n]);
      EXPECT(ic::applyIncrement(c, da, s.cfg, s.tracers));
      EXPECT(near(sum(c.aicen), a0, ic::puny + kTol));
      if (reversible) {
        EXPECT(sameBulk(s, c, before));
        ++nDown;
      } else {
        ++nDownOther;
        lost += sum(before.vicen) - sum(c.vicen);
        asked += da;
      }
    }
  }
  oops::Log::info() << "pairs: +da,-da returned " << nUp << " of " << nUp << "; -da,+da returned "
                     << nDown << ", and " << nDownOther << " did not (a category was emptied or "
                     << "thick ice shrank): mean ice lost " << lost / asked
                     << " m per unit of concentration" << std::endl;
  EXPECT(nUp > 5000 && nDown > 5000);
}

// 1,000 alternating or zero-mean increments leave no trend.
CASE("1000 alternating and zero-mean increments") {
  const Setup s = makeSetup();
  Column start = openWater(s);
  setIce(s, start, 0, 0.20, 0.30, 0.05);
  setIce(s, start, 2, 0.50, 2.00, 0.30);
  const int N = 1000;
  const double tol = kTol * std::sqrt(static_cast<double>(N));

  Column c = start;
  for (int i = 0; i < N; ++i) ic::applyIncrement(c, i % 2 ? 0.01 : -0.01, s.cfg, s.tracers);
  EXPECT(sameBulk(s, c, start, tol));
  EXPECT(sameCategory(c, start, 2));                 // the thick ice was never touched

  std::mt19937 rng(4);
  std::uniform_real_distribution<double> u(1.0e-5, 2.0e-3);
  std::vector<double> noise;
  for (int i = 0; i < N / 2; ++i) {
    noise.push_back(u(rng));
    noise.push_back(-noise.back());
  }
  std::shuffle(noise.begin(), noise.end(), rng);
  c = start;
  for (double da : noise) ic::applyIncrement(c, da, s.cfg, s.tracers);
  EXPECT(sameBulk(s, c, start, tol));
  oops::Log::info() << "after " << N << " zero-mean increments ice volume changed by "
                     << sum(c.vicen) - sum(start.vicen) << " m, snow by "
                     << sum(c.vsnon) - sum(start.vsnon) << " m (tolerance " << tol << ")"
                     << std::endl;
}

CASE("edge cases") {
  Setup s = makeSetup();
  const size_t iT = s.index("Tsfcn"), iQs = s.index("qsno001");

  // open water: nothing to remove; ice is created at the freezing temperature
  Column c = openWater(s);
  const Column water = c;
  EXPECT(!ic::applyIncrement(c, -0.3, s.cfg, s.tracers) && same(c, water));
  EXPECT(!ic::applyIncrement(c, 5.0e-5, s.cfg, s.tracers) && same(c, water));   // < min conc.
  EXPECT(ic::applyIncrement(c, 0.3, s.cfg, s.tracers));
  EXPECT(c.aicen[0] == 0.3 && near(c.vicen[0], 0.06) && c.vsnon[0] == 0.0);
  EXPECT(c.tracers[iT][0] == kTf && c.tracers[iQs][0] == kNoSnow);
  EXPECT(c.tracers[s.index("alvl")][0] == 1.0 && c.tracers[s.index("vlvl")][0] == 1.0);
  EXPECT(c.tracers[s.index("sice004")][0] == ic::newIceSalinity(4, 7));
  EXPECT(c.tracers[s.index("qice004")][0] == ic::enthalpyMush(kTf, ic::newIceSalinity(4, 7)));
  EXPECT(c.tracers[s.index("smice001")][0] == 330.0 && c.tracers[s.index("rsnw001")][0] == 100.0);
  EXPECT(c.tracers[s.index("iage")][0] == 0.0 && c.tracers[s.index("apnd")][0] == 0.0);
  for (int n = 1; n < kNcat; ++n) EXPECT(sameCategory(c, water, n));
  EXPECT(ic::invalid(c, s.cfg, s.tracers).empty());
  // ... and taking it away again gives back open water
  EXPECT(ic::applyIncrement(c, -0.3, s.cfg, s.tracers) && same(c, water));

  // new ice with snow; brackish water (freezing above -1.8 C) gets -1.8 C ice
  Setup snowy = s;
  snowy.cfg.newIceSnowRatio = 0.2;
  c = openWater(s, -0.4);
  EXPECT(ic::applyIncrement(c, 0.1, snowy.cfg, snowy.tracers));
  EXPECT(near(c.vsnon[0], 0.1 * 0.2 * 0.2) && c.tracers[iT][0] == ic::Tocnfrz);
  EXPECT(c.tracers[iQs][0] == ic::snowEnthalpy(ic::Tocnfrz));

  // the cell is full: nothing is added; nearly full: filled to 1
  c = openWater(s);
  setIce(s, c, 1, 0.4, 1.0, 0.1);
  setIce(s, c, 3, 0.6, 3.0, 0.2);
  Column full = c;
  EXPECT(!ic::applyIncrement(c, 0.2, s.cfg, s.tracers) && same(c, full));
  setIce(s, c, 3, 0.55, 3.0, 0.2);
  EXPECT(ic::applyIncrement(c, 0.2, s.cfg, s.tracers) && near(sum(c.aicen), 1.0, 1.0e-15));

  // thinnest ice is 1.0 m, below the limit: it gains the area (snow and all)
  c = openWater(s);
  setIce(s, c, 1, 0.30, 1.0, 0.10);
  setIce(s, c, 3, 0.50, 3.0, 0.20);
  Column before = c;
  EXPECT(ic::applyIncrement(c, 0.05, s.cfg, s.tracers));
  EXPECT(near(c.aicen[1], 0.35) && near(c.vicen[1], 0.35) && near(c.vsnon[1], 0.035));
  EXPECT(c.aicen[0] == 0.0 && sameCategory(c, before, 3));
  // ... with the limit below it, new ice goes into category 1
  Setup thin = s;
  thin.cfg.maxAddedIceThickness = 0.0;
  c = before;
  EXPECT(ic::applyIncrement(c, 0.05, thin.cfg, thin.tracers));
  EXPECT(near(c.aicen[0], 0.05) && near(c.vicen[0], 0.01) && sameCategory(c, before, 1));
  // ... but category 1 ice always gains the area, whatever the limit
  c = openWater(s);
  setIce(s, c, 0, 0.30, 0.6, 0.10);
  EXPECT(ic::applyIncrement(c, 0.05, thin.cfg, thin.tracers));
  EXPECT(near(c.aicen[0], 0.35) && near(c.vicen[0], 0.35 * 0.6));

  // a single thick category: new ice beside it; removal keeps its thickness
  c = openWater(s);
  setIce(s, c, 3, 0.50, 3.0, 0.20);
  before = c;
  EXPECT(ic::applyIncrement(c, 0.05, s.cfg, s.tracers));
  EXPECT(near(sum(c.vicen), 1.5 + 0.05 * 0.2) && sameCategory(c, before, 3));
  c = before;
  EXPECT(ic::applyIncrement(c, -0.05, s.cfg, s.tracers));
  EXPECT(near(c.aicen[3], 0.45) && near(c.vicen[3], 1.35) && near(c.vsnon[3], 0.09));

  // removal empties the thinnest category first and takes the rest from the next
  c = openWater(s);
  setIce(s, c, 0, 0.04, 0.3, 0.02);
  setIce(s, c, 1, 0.30, 1.0, 0.10);
  EXPECT(ic::applyIncrement(c, -0.10, s.cfg, s.tracers));
  EXPECT(sameCategory(c, water, 0));
  EXPECT(near(c.aicen[1], 0.24) && near(c.vicen[1], 0.24) && near(c.vsnon[1], 0.024));

  // what would be left is below the minimum concentration: open water
  c = openWater(s);
  setIce(s, c, 0, 0.1, 0.3, 0.02);
  setIce(s, c, 4, 0.2, 6.0, 0.30);
  EXPECT(ic::applyIncrement(c, -0.29995, s.cfg, s.tracers) && same(c, water));

  // the validator sees what it should
  c = before;
  EXPECT(ic::invalid(c, s.cfg, s.tracers).empty());
  c.vicen[3] = 0.5 * 5.0;                                      // 5 m in category 4
  EXPECT(!ic::invalid(c, s.cfg, s.tracers).empty());
  c = before;
  c.tracers[s.index("iage")][0] = 5.0;                         // stale tracer, empty category
  EXPECT(!ic::invalid(c, s.cfg, s.tracers).empty());
  c = before;
  c.aicen[0] = -0.1;
  EXPECT(!ic::invalid(c, s.cfg, s.tracers).empty());
  c = before;
  setIce(s, c, 1, 0.6, 1.0, 0.0);                              // sum 1.1
  EXPECT(!ic::invalid(c, s.cfg, s.tracers).empty());
}

CASE("random increments, default options") {
  testRandomIncrements(makeSetup(), 2);
}

CASE("random increments, new ice only in category 1 with snow") {
  Setup s = makeSetup();
  s.cfg.maxAddedIceThickness = 0.0;           // only category 1 ice is extended
  s.cfg.newIceThickness = 0.58;               // new ice as CICE's own insertion makes it
  s.cfg.newIceSnowRatio = 0.2;
  testRandomIncrements(s, 5);
}

}  // namespace

int main(int argc, char ** argv) {
  return eckit::testing::run_tests(argc, argv);
}
