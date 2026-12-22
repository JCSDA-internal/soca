/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "soca/PostProcess/IceColumn.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace soca {
namespace icecolumn {

namespace {

const double kInfinity = std::numeric_limits<double>::infinity();

// The cell's freezing temperature, for Tsfcn of an emptied category and for new ice.
// Icepack computes it from the sea surface salinity (icepack_sea_freezing_temperature
// in icepack_therm_shared.F90), and the model keeps the result in Tsfcn of categories
// without ice (zap_small_areas in icepack_itd.F90; on a production restart it equals
// the mushy liquidus of the surface salinity to 1e-7 C); it is read from there. A
// cell with ice in every category has no such value and gets Tocnfrz. That reaches
// Tsfcn of a category emptied in such a cell, but never new ice, which is only
// created when category 1 is empty.
double freezingTemperature(const Column & col, const std::vector<Tracer> & tracers) {
  for (size_t t = 0; t < tracers.size(); ++t) {
    if (tracers[t].newIceRule != NewIceRule::surfaceTemperature) continue;
    for (size_t n = 0; n < col.aicen.size(); ++n) {
      if (col.aicen[n] == 0.0) return col.tracers[t][n];
    }
  }
  return Tocnfrz;
}

void scaleCategory(Column & col, size_t n, double factor) {
  col.aicen[n] *= factor;
  col.vicen[n] *= factor;
  col.vsnon[n] *= factor;
}

void emptyCategory(Column & col, size_t n, const std::vector<Tracer> & tracers, double Tf) {
  col.aicen[n] = col.vicen[n] = col.vsnon[n] = 0.0;
  for (size_t t = 0; t < tracers.size(); ++t) {
    const Tracer & tr = tracers[t];
    col.tracers[t][n] = tr.newIceRule == NewIceRule::surfaceTemperature ? Tf : tr.emptyValue;
  }
}

// The value of a tracer on new ice at temperature T, with or without snow. For a
// snow tracer this is also its value when ice gets its first snow or loses its last.
double newIceValue(const Tracer & tr, double T, bool hasSnow) {
  switch (tr.newIceRule) {
    case NewIceRule::sameAsEmpty:        return tr.emptyValue;
    case NewIceRule::surfaceTemperature: return T;
    case NewIceRule::iceEnthalpy:        return enthalpyMush(T, tr.newIceSalinity);
    case NewIceRule::snowEnthalpy:       return hasSnow ? snowEnthalpy(T) : tr.newIceValue;
    default:                             return tr.newIceValue;     // NewIceRule::constant
  }
}

// New ice of concentration `area`, `thickness` thick under snow of depth `snowDepth`,
// in the category of that thickness, which must be empty: level, without ponds, at
// the freezing temperature `Tf` but not warmer than Tocnfrz, with the salinity
// profile Icepack gives initial ice (icepack_init_salinity). The limit matters in
// brackish water, where the freezing temperature is close to 0 C and ice of this
// salinity would be mostly liquid. This is not the frazil of Icepack's add_new_ice
// (icepack_therm_itd.F90), which under mushy thermodynamics is 75% liquid at the sea
// surface salinity less 3 ppt.
void seedCategory(Column & col, double area, double thickness, double snowDepth,
                  const std::vector<double> & bounds, const std::vector<Tracer> & tracers,
                  double Tf) {
  const double T = std::min(Tf, Tocnfrz);
  size_t n = 0;
  while (thickness > bounds[n + 1]) ++n;      // the last bound is infinity
  col.aicen[n] = area;
  col.vicen[n] = area * thickness;
  col.vsnon[n] = area * snowDepth;
  for (size_t t = 0; t < tracers.size(); ++t) {
    col.tracers[t][n] = newIceValue(tracers[t], T, snowDepth > 0.0);
  }
}

// Brine salinity (ppt) on the liquidus at temperature T: liquidus_brine_salinity_mush
// (icepack_mushy_physics.F90).
double liquidusBrineSalinity(double T) {
  const double az1 = -18.48, bz1 = 0.0, az2 = -10.3085, bz2 = 62.4;
  const double Tbreak = -7.6362968855167352;
  if (T > Tbreak) return (T + bz1 / az1) / (T / 1000.0 + (1.0 + bz1 / 1000.0) / az1);
  return (T + bz2 / az2) / (T / 1000.0 + (1.0 + bz2 / 1000.0) / az2);
}

const double kBoundsTolerance = 1.0e-9;      // m

bool insideCategory(double h, size_t n, const Config & cfg) {
  return h > 0.0 && h >= cfg.bounds[n] - kBoundsTolerance
         && h <= cfg.bounds[n + 1] + kBoundsTolerance;
}

std::string at(const std::string & what, size_t n, double value) {
  return what + " in category " + std::to_string(n + 1) + " (" + std::to_string(value) + ")";
}

}  // namespace

// -----------------------------------------------------------------------------

std::vector<double> ciceCategoryBounds(int ncat) {
  // icepack_init_itd (icepack_itd.F90), kcatbound = 0
  const double cc1 = 3.0 / ncat, cc2 = 15.0 * cc1, cc3 = 3.0;
  std::vector<double> bounds(ncat + 1, 0.0);
  for (int n = 1; n < ncat; ++n) {
    const double x = static_cast<double>(n - 1) / ncat;
    bounds[n] = bounds[n - 1] + cc1 + cc2 * (1.0 + std::tanh(cc3 * (x - 1.0)));
  }
  bounds[ncat] = kInfinity;
  return bounds;
}

// -----------------------------------------------------------------------------

void Config::check() const {
  auto require = [](bool ok, const std::string & msg) {
    if (!ok) throw std::invalid_argument("ice post-processing: " + msg);
  };
  require(bounds.size() >= 2
          && std::adjacent_find(bounds.begin(), bounds.end(), std::greater_equal<double>())
             == bounds.end(),
          "category bounds must increase");
  require(minIncrement >= 0.0 && minConcentration >= 0.0,
          "min increment and min concentration must not be negative");
  require(minConcentration < 1.0, "min concentration must be below 1");
  require(newIceThickness > bounds[0] && newIceThickness <= bounds[1],
          "new ice thickness must lie in category 1");
  require(newIceSnowRatio >= 0.0 && newIceSnowRatio <= maxSnowRatio,
          "new ice snow ratio must lie between 0 and max snow to ice thickness ratio");
  require(maxThicknessFactor >= 1.0, "max thickness factor must not be below 1");
}

// -----------------------------------------------------------------------------

std::string stem(const std::string & name) {
  return name.substr(0, name.find_last_not_of("0123456789") + 1);
}

std::vector<Tracer> makeTracers(const std::vector<std::string> & names) {
  std::map<std::string, int> nLayers;
  for (const std::string & name : names) ++nLayers[stem(name)];

  std::vector<Tracer> tracers;
  for (const std::string & name : names) {
    const std::string stem = icecolumn::stem(name);
    const int layer = stem.size() < name.size() ? std::stoi(name.substr(stem.size())) : 1;
    Tracer t;
    t.name = name;
    if (stem == "Tsfcn") {
      t.newIceRule = NewIceRule::surfaceTemperature;
    } else if (stem == "sice") {
      t.newIceValue = newIceSalinity(layer, nLayers[stem]);
    } else if (stem == "qice") {
      t.newIceRule = NewIceRule::iceEnthalpy;
      t.newIceSalinity = newIceSalinity(layer, nLayers[stem]);
    } else if (stem == "qsno") {
      t.newIceRule = NewIceRule::snowEnthalpy;
      t.newIceValue = -rhos * Lfresh;
      t.ofSnow = true;
    } else if (stem == "alvl" || stem == "vlvl") {
      t.newIceValue = 1.0;                        // new ice is level, as in add_new_ice
    } else if (stem == "smice" || stem == "rhos" || stem == "rsnw") {
      t.newIceRule = NewIceRule::sameAsEmpty;
      t.ofSnow = true;
    } else if (stem == "smliq") {
      t.ofSnow = true;                            // 0 on new ice and on new snow
    } else if (stem != "iage" && stem != "apnd" && stem != "hpnd" && stem != "ipnd") {
      // those four are 0 on new ice; age and pond area as in add_new_ice
      throw std::invalid_argument("ice post-processing: no rule for restart variable " + name);
    }
    tracers.push_back(t);
  }
  return tracers;
}

// -----------------------------------------------------------------------------

// seen_: [0] categories outside their bounds, then for tracer t, from 1 + 4t:
// -(lowest) and highest value in empty categories, the same two on snow-free ice.
// Lows are stored negated so that one maximum merges the scans of parallel tasks.
RestartScan::RestartScan(size_t nTracers) : seen_(1 + 4 * nTracers, -kInfinity) {
  seen_[0] = 0.0;
}

void RestartScan::add(const Column & col, const Config & cfg) {
  for (size_t n = 0; n < col.aicen.size(); ++n) {
    const bool occupied = col.aicen[n] > 0.0;
    if (occupied && !insideCategory(col.vicen[n] / col.aicen[n], n, cfg)) seen_[0] += 1.0;
    if (occupied && col.vsnon[n] > 0.0) continue;
    for (size_t t = 0; t < col.tracers.size(); ++t) {
      double * range = &seen_[1 + 4 * t + (occupied ? 2 : 0)];
      range[0] = std::max(range[0], -col.tracers[t][n]);
      range[1] = std::max(range[1], col.tracers[t][n]);
    }
  }
}

void RestartScan::finish(std::vector<Tracer> & tracers) const {
  if (seen_[0] > 0.0) {
    throw std::runtime_error("ice post-processing: occupied categories of the restart lie "
        "outside the category bounds (" + std::to_string(static_cast<int>(seen_[0]))
        + " on one task); the bounds are not the model's");
  }
  for (size_t t = 0; t < tracers.size(); ++t) {
    Tracer & tr = tracers[t];
    const double lo = -seen_[1 + 4 * t], hi = seen_[2 + 4 * t];
    const double loSnowFree = -seen_[3 + 4 * t], hiSnowFree = seen_[4 + 4 * t];
    const bool isSnowEnthalpy = tr.newIceRule == NewIceRule::snowEnthalpy;
    if (tr.newIceRule == NewIceRule::surfaceTemperature) continue;   // the freezing temperature
    if (isSnowEnthalpy && loSnowFree == hiSnowFree) tr.newIceValue = loSnowFree;
    if (lo > hi) continue;                                // no empty category seen
    bool agree = lo == hi;
    if (agree) tr.emptyValue = lo;
    if (isSnowEnthalpy) {
      // the model leaves 0 or the snow-free value in empty categories
      agree = (lo == 0.0 || lo == tr.newIceValue) && (hi == 0.0 || hi == tr.newIceValue);
    }
    if (!agree) {
      throw std::runtime_error("ice post-processing: " + tr.name + " holds more than one value "
          "in categories without ice; the restart is not a clean model restart");
    }
  }
}

// -----------------------------------------------------------------------------

namespace {

// Thickness increment `dh` of the mean thickness over the ice. The categories with
// an upper bound get thicker or thinner by one factor, which moves their mean
// thickness by `dh`. The open category, which no bound would stop, changes by `dh`
// itself. The mean thickness of the cell then moves by `dh`, unless a limit is
// reached: no category changes by more than the factor Config::maxThicknessFactor,
// and none leaves the bounds of its category (ice is not moved to another category,
// which would mix its tracers with the ice there). Areas, snow and tracers stay as
// they are (enthalpy and salinity are per unit volume). Returns the change of volume.
double changeThickness(Column & col, double dh, const Config & cfg) {
  const size_t ncat = col.aicen.size();
  const double area = std::accumulate(col.aicen.begin(), col.aicen.end(), 0.0);
  if (std::abs(dh) <= cfg.minIncrement || area <= 0.0) return 0.0;
  auto limited = [&cfg](double factor) {
    return std::min(cfg.maxThicknessFactor, std::max(1.0 / cfg.maxThicknessFactor, factor));
  };
  double boundedArea = 0.0, boundedVolume = 0.0;
  for (size_t n = 0; n < ncat; ++n) {
    if (std::isfinite(cfg.bounds[n + 1])) {
      boundedArea += col.aicen[n];
      boundedVolume += col.vicen[n];
    }
  }
  const double boundedFactor =
      boundedVolume > 0.0 ? limited((boundedVolume + dh * boundedArea) / boundedVolume) : 1.0;
  double change = 0.0;
  for (size_t n = 0; n < ncat; ++n) {
    if (col.aicen[n] == 0.0) continue;
    const double before = col.vicen[n];
    const double factor = std::isfinite(cfg.bounds[n + 1])
        ? boundedFactor : limited((before + dh * col.aicen[n]) / before);
    // never the opposite of the increment's sign, also for ice lying on a bound
    const double after = dh > 0.0
        ? std::max(before, std::min(before * factor, cfg.bounds[n + 1] * col.aicen[n]))
        : std::min(before, std::max(before * factor, cfg.bounds[n] * col.aicen[n]));
    col.vicen[n] = after;
    change += after - before;
  }
  return change;
}

// Snow depth increment `dhs` of the mean snow depth over the ice. The snow volume of
// every category is multiplied by one factor, so the snow stays distributed over the
// categories as it was. Added snow stops at Config::maxSnowRatio times the ice
// thickness of the category (the model floods deeper snow into ice, flood_ice in
// icepack_therm_mushy.F90); snow that is deeper already is left alone. Where the
// cell has ice but no snow at all, every category gets snow of depth `dhs`, with the
// same limit. Snow tracers are only set where a category gets its first snow or
// loses its last. Returns the change of volume.
double changeSnow(Column & col, double dhs, const Config & cfg,
                  const std::vector<Tracer> & tracers) {
  const double area = std::accumulate(col.aicen.begin(), col.aicen.end(), 0.0);
  if (std::abs(dhs) <= cfg.minIncrement || area <= 0.0) return 0.0;
  const double mean = std::accumulate(col.vsnon.begin(), col.vsnon.end(), 0.0) / area;
  const double factor = mean > 0.0 ? std::max(0.0, (mean + dhs) / mean) : 0.0;
  double change = 0.0;
  for (size_t n = 0; n < col.aicen.size(); ++n) {
    if (col.aicen[n] == 0.0) continue;
    const double before = col.vsnon[n];
    const double limit = std::max(before, cfg.maxSnowRatio * col.vicen[n]);
    const double asked = mean > 0.0 ? before * factor : std::max(0.0, dhs) * col.aicen[n];
    const double after = std::min(asked, limit);
    col.vsnon[n] = after;
    change += after - before;
    const bool hadSnow = before > 0.0, hasSnow = after > 0.0;
    if (hadSnow != hasSnow) {
      // the category got its first snow or lost its last. First snow is at 0 C, as
      // the model's snowfall ("Add new snowfall at top surface" in
      // icepack_therm_vertical.F90); snow-free ice holds the same enthalpy
      for (size_t t = 0; t < tracers.size(); ++t) {
        if (tracers[t].ofSnow) col.tracers[t][n] = newIceValue(tracers[t], 0.0, hasSnow);
      }
    }
  }
  return change;
}

// Concentration increment. Returns false, with the column untouched, when there
// is nothing to apply.
bool changeConcentration(Column & col, const Increment & incr, const Config & cfg,
                         const std::vector<Tracer> & tracers) {
  const double da = incr.concentration;
  if (std::abs(da) <= cfg.minIncrement) return false;
  const size_t ncat = col.aicen.size();
  const double total = std::accumulate(col.aicen.begin(), col.aicen.end(), 0.0);
  const double Tf = freezingTemperature(col, tracers);

  const bool proportional = cfg.split == ConcentrationSplit::proportional;

  if (da < 0.0) {
    double target = std::max(0.0, total + da);
    if (target < cfg.minConcentration) target = 0.0;
    if (target >= total) return false;      // no ice to remove
    if (target == 0.0) {
      // open water: every category is emptied
      for (size_t n = 0; n < ncat; ++n) {
        if (col.aicen[n] > 0.0) emptyCategory(col, n, tracers, Tf);
      }
    } else if (proportional) {
      // every category loses the same share of its area; what is left of it keeps its
      // thickness, snow depth and tracers
      for (size_t n = 0; n < ncat; ++n) {
        if (col.aicen[n] == 0.0) continue;
        if (col.aicen[n] * target / total < puny) {     // the model would remove it
          emptyCategory(col, n, tracers, Tf);           // (zap_small_areas)
        } else {
          scaleCategory(col, n, target / total);
        }
      }
    } else {
      // the thinnest ice is removed first; what is left of a category keeps its
      // thickness, snow depth and tracers
      double remove = total - target;
      for (size_t n = 0; n < ncat && remove > 0.0; ++n) {
        if (col.aicen[n] == 0.0) continue;
        const double left = col.aicen[n] - remove;
        if (left < puny) {      // the model would remove it (zap_small_areas)
          remove -= col.aicen[n];
          emptyCategory(col, n, tracers, Tf);
        } else {
          scaleCategory(col, n, left / col.aicen[n]);
          remove = 0.0;
        }
      }
    }
  } else {
    // Add area: to the ice of the cell, or as new ice.
    const double target = std::min(1.0, total + da);
    const double add = target - total;
    if (target < cfg.minConcentration || add < puny) return false;      // nothing to add
    size_t n = 0;
    while (n < ncat && col.aicen[n] == 0.0) ++n;
    if (n == ncat) {
      // no ice in the cell: new ice with the thickness and snow depth of the increment,
      // inside the limits for new and added ice
      const double thickness = std::max(cfg.newIceThickness,
                                        std::min(incr.thickness, cfg.maxAddedIceThickness));
      const double snowDepth = std::max(cfg.newIceSnowRatio * thickness,
                                        std::min(incr.snowDepth, cfg.maxSnowRatio * thickness));
      seedCategory(col, add, thickness, snowDepth, cfg.bounds, tracers, Tf);
    } else if (proportional) {
      // every category gains the same share of its area, with the same thickness, snow
      // depth and tracers
      for (size_t m = n; m < ncat; ++m) scaleCategory(col, m, target / total);
    } else if (n == 0 || col.vicen[n] <= cfg.maxAddedIceThickness * col.aicen[n]) {
      // the thinnest ice is in category 1 or thin enough: it covers more of the cell,
      // with the same thickness, snow depth and tracers
      scaleCategory(col, n, (col.aicen[n] + add) / col.aicen[n]);
    } else {
      // the thinnest ice is too thick to extend: new ice in category 1, which is empty
      seedCategory(col, add, cfg.newIceThickness, cfg.newIceSnowRatio * cfg.newIceThickness,
                   cfg.bounds, tracers, Tf);
    }
  }
  return true;
}

}  // namespace

Applied applyIncrement(Column & col, const Increment & incr, const Config & cfg,
                       const std::vector<Tracer> & tracers) {
  Applied applied;
  applied.iceVolume = changeThickness(col, incr.thickness, cfg);
  applied.snowVolume = changeSnow(col, incr.snowDepth, cfg, tracers);
  applied.changed = changeConcentration(col, incr, cfg, tracers)
                    || applied.iceVolume != 0.0 || applied.snowVolume != 0.0;
  return applied;
}

// -----------------------------------------------------------------------------

std::string invalid(const Column & col, const Config & cfg,
                    const std::vector<Tracer> & tracers) {
  const double qiceMin = -rhoi * (Lfresh + cp_ice * 100.0);    // fresh ice at -100 C
  const double qsnoMin = -rhos * (Lfresh + cp_ice * 100.0);    // snow at -100 C
  const size_t ncat = col.aicen.size();
  double total = 0.0;
  for (size_t n = 0; n < ncat; ++n) {
    const double a = col.aicen[n], v = col.vicen[n], s = col.vsnon[n];
    total += a;
    if (!(a >= 0.0)) return at("negative aicen", n, a);
    if (!(v >= 0.0)) return at("negative vicen", n, v);
    if (!(s >= 0.0)) return at("negative vsnon", n, s);
    if (a == 0.0) {
      if (v != 0.0 || s != 0.0) return at("volume without area", n, v + s);
      for (size_t t = 0; t < tracers.size(); ++t) {
        const double x = col.tracers[t][n];
        const Tracer & tr = tracers[t];
        const bool ok = tr.newIceRule == NewIceRule::surfaceTemperature || x == tr.emptyValue
            || (tr.newIceRule == NewIceRule::snowEnthalpy && x == tr.newIceValue);
        if (!ok) return at(tr.name + " not reset in an empty category", n, x);
      }
    } else {
      if (!insideCategory(v / a, n, cfg)) return at("thickness outside its category", n, v / a);
      for (size_t t = 0; t < tracers.size(); ++t) {
        const double x = col.tracers[t][n];
        const NewIceRule rule = tracers[t].newIceRule;
        bool ok = std::isfinite(x);
        if (rule == NewIceRule::surfaceTemperature) ok = x >= -100.0 && x <= 0.01;
        if (rule == NewIceRule::iceEnthalpy) ok = x >= qiceMin && x < 0.0;
        if (rule == NewIceRule::snowEnthalpy && s > 0.0) ok = x >= qsnoMin && x < 0.0;
        if (!ok) return at(tracers[t].name + " out of range", n, x);
      }
    }
  }
  if (!(total <= 1.0 + 1.0e-12)) return "sum of aicen above 1 (" + std::to_string(total) + ")";
  return "";
}

// -----------------------------------------------------------------------------

double newIceSalinity(int layer, int nLayers) {
  // saltmax from icepack_parameters.F90, nsal and msal from icepack_salinity_profile
  const double saltmax = 3.2, nsal = 0.407, msal = 0.573, pi = 3.14159265358979323846;
  const double zn = (layer - 0.5) / nLayers;
  return 0.5 * saltmax * (1.0 - std::cos(pi * std::pow(zn, nsal / (msal + zn))));
}

double enthalpyMush(double T, double S) {
  const double phi = S / std::max(liquidusBrineSalinity(T), S);     // liquid fraction
  return phi * (cp_ocn * rhow - cp_ice * rhoi) * T + rhoi * cp_ice * T
         - (1.0 - phi) * rhoi * Lfresh;
}

double snowEnthalpy(double T) {
  return -rhos * (Lfresh - cp_ice * T);
}

}  // namespace icecolumn
}  // namespace soca
