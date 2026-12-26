/*
 * (C) Copyright 2025- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "soca/PostProcess/PostProcessIce.h"

#include <netcdf.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>

#include "atlas/array.h"
#include "atlas/field.h"
#include "eckit/config/LocalConfiguration.h"
#include "eckit/exception/Exceptions.h"
#include "oops/mpi/mpi.h"
#include "oops/util/Logger.h"

#include "soca/Geometry/Geometry.h"
#include "soca/Increment/Increment.h"
#include "soca/PostProcess/IceColumn.h"
#include "soca/State/State.h"

namespace soca {

namespace {

typedef atlas::array::ArrayView<double, 2> View;

// soca field of each per-category CICE restart variable; <C> is the category and
// <L> the layer. A restart variable that is not here stops the run: add it here,
// to the fields metadata, and give it a rule in icecolumn::makeTracers.
const std::map<std::string, std::string> kFieldNames = {
  {"aicen", "sea_ice_category<C>_area_fraction"},
  {"vicen", "sea_ice_category<C>_volume"},
  {"vsnon", "sea_ice_snow_category<C>_volume"},
  {"Tsfcn", "sea_ice_category<C>_surface_temperature"},
  {"iage",  "sea_ice_category<C>_age"},
  {"alvl",  "sea_ice_category<C>_level_ice_area_fraction"},
  {"vlvl",  "sea_ice_category<C>_level_ice_volume_fraction"},
  {"apnd",  "sea_ice_category<C>_pond_area_fraction"},
  {"hpnd",  "sea_ice_category<C>_pond_depth"},
  {"ipnd",  "sea_ice_category<C>_pond_lid_thickness"},
  {"qice",  "sea_ice_category<C>_layer<L>_enthalpy"},
  {"sice",  "sea_ice_category<C>_layer<L>_ice_salinity"},
  {"qsno",  "sea_ice_snow_category<C>_layer<L>_enthalpy"},
  {"smice", "sea_ice_snow_category<C>_layer<L>_ice_mass"},
  {"smliq", "sea_ice_snow_category<C>_layer<L>_liquid_mass"},
  {"rhos",  "sea_ice_snow_category<C>_layer<L>_density"},
  {"rsnw",  "sea_ice_snow_category<C>_layer<L>_grain_radius"}};

std::string fieldName(const std::string & ciceName, size_t category) {
  const size_t stemLength = icecolumn::stem(ciceName).size();
  const auto it = kFieldNames.find(ciceName.substr(0, stemLength));
  if (it == kFieldNames.end()) {
    throw eckit::UserError("PostProcessIce: the restart has the per-category variable "
                           + ciceName + ", which the post-processing does not know", Here());
  }
  std::string name = it->second;
  name.replace(name.find("<C>"), 3, std::to_string(category));
  if (name.find("<L>") != std::string::npos) {
    name.replace(name.find("<L>"), 3, std::to_string(std::stoi(ciceName.substr(stemLength))));
  }
  return name;
}

// Reads the header of the CICE restart `path`. Returns the names of its per-category
// variables, in the order they have in the file, and sets `ncat` to the number of
// categories. A per-category variable is one with the dimensions (ncat, nj, ni), such
// as aicen or qice001; a variable without the ncat dimension, such as iceumask(nj, ni),
// is left out.
std::vector<std::string> categoryVariables(const std::string & path, size_t & ncat) {
  auto check = [&path](int status) {
    if (status != NC_NOERR) {
      throw eckit::UserError("PostProcessIce: " + path + ": " + nc_strerror(status), Here());
    }
  };
  int ncid, catdim, nvars;
  check(nc_open(path.c_str(), NC_NOWRITE, &ncid));
  check(nc_inq_dimid(ncid, "ncat", &catdim));
  check(nc_inq_dimlen(ncid, catdim, &ncat));
  check(nc_inq_nvars(ncid, &nvars));
  std::vector<std::string> names;
  for (int v = 0; v < nvars; ++v) {
    char name[NC_MAX_NAME + 1];
    int ndims, dimids[NC_MAX_VAR_DIMS];
    check(nc_inq_var(ncid, v, name, nullptr, &ndims, dimids, nullptr));
    if (ndims == 3 && dimids[0] == catdim) names.push_back(name);
  }
  nc_close(ncid);
  return names;
}

// Budget of one hemisphere, summed over cells with the cell area as weight.
const size_t kQuantities = 5;       // per category: area, ice, snow, ice heat, snow heat
// Counts: three for the hemisphere, then kSignCounts for the positive and as many for
// the negative increments of each kind. "Asked" is the increment and "applied" what
// was changed; for the area, "possible" is what keeps the concentration within 0 to 1.
enum Count {kCellsModified, kCategoriesEmptied, kCategoriesCreated, kHemisphereCounts};
enum SignCount {kAreaAsked, kAreaPossible, kAreaApplied, kIceAsked, kIceApplied,
                kSnowAsked, kSnowApplied, kSignCounts};
const size_t kCounts = kHemisphereCounts + 2 * kSignCounts;
const char * const kQuantityNames[kQuantities] = {
  "area (1e3 km2)", "ice volume (km3)", "snow volume (km3)", "ice heat (EJ)", "snow heat (EJ)"};
const double kQuantityUnits[kQuantities] = {1e9, 1e9, 1e9, 1e18, 1e18};

}  // namespace

// -----------------------------------------------------------------------------

PostProcessIce::PostProcessIce(const Geometry & geom, const eckit::Configuration & conf)
  : geom_(geom) {
  params_.validateAndDeserialize(conf);
}

// -----------------------------------------------------------------------------

std::vector<std::string> PostProcessIce::incrementVariables() const {
  std::vector<std::string> names = {"sea_ice_area_fraction"};
  if (params_.applyThickness) names.push_back("sea_ice_thickness");
  if (params_.applySnowDepth) names.push_back("sea_ice_snow_thickness");
  return names;
}

// -----------------------------------------------------------------------------

void PostProcessIce::postprocess(const Increment & increment) const {
  const std::string & input = params_.ciceRestart.value().input.value();
  const auto & comm = geom_.getComm();

  // --- checks before any field is read: the increment, the header of the restart
  //     and the configuration
  for (const std::string & required : incrementVariables()) {
    if (!increment.fieldSet().has(required)) {
      throw eckit::UserError("PostProcessIce: the increment has no " + required, Here());
    }
  }
  size_t ncat = 0;
  const std::vector<std::string> ciceNames = categoryVariables(input, ncat);
  for (const std::string required : {"aicen", "vicen", "vsnon", "Tsfcn", "qice001", "sice001",
                                     "qsno001"}) {
    if (std::find(ciceNames.begin(), ciceNames.end(), required) == ciceNames.end()) {
      throw eckit::UserError("PostProcessIce: " + input + " has no " + required, Here());
    }
  }

  icecolumn::Config cfg;
  cfg.bounds = icecolumn::ciceCategoryBounds(ncat);
  if (params_.bounds.value() != boost::none) {
    cfg.bounds = *params_.bounds.value();
    cfg.bounds.push_back(std::numeric_limits<double>::infinity());
    if (cfg.bounds.size() != ncat + 1) {
      throw eckit::UserError("PostProcessIce: `category bounds` needs one value for each of the "
                             + std::to_string(ncat) + " categories of the restart", Here());
    }
  }
  cfg.minIncrement = params_.minIncrement;
  cfg.minConcentration = params_.minConcentration;
  cfg.split = params_.split;
  cfg.newIceThickness = params_.newIceThickness;
  cfg.newIceSnowRatio = params_.newIceSnowRatio;
  cfg.maxAddedIceThickness = params_.maxAddedIceThickness;
  cfg.maxSnowRatio = params_.maxSnowRatio;
  cfg.maxThicknessFactor = params_.maxThicknessFactor;
  cfg.check();

  // The soca field of every category of every variable, and the rule of every tracer.
  // Both are errors for a variable the post-processing does not know.
  std::vector<std::string> fieldNames, tracerNames;
  for (const std::string & name : ciceNames) {
    for (size_t c = 1; c <= ncat; ++c) fieldNames.push_back(fieldName(name, c));
    if (name != "aicen" && name != "vicen" && name != "vsnon") tracerNames.push_back(name);
  }
  std::vector<icecolumn::Tracer> tracers = icecolumn::makeTracers(tracerNames);

  // --- read every per-category variable of the restart
  eckit::LocalConfiguration readConf;
  readConf.set("read_from_file", 1);
  readConf.set("basename", "");
  readConf.set("ice_filename", input);
  readConf.set("date", increment.validTime().toString());
  readConf.set("state variables", fieldNames);
  State restart(geom_, readConf);

  auto views = [&](const std::string & ciceName) {
    std::vector<View> v;
    for (size_t c = 1; c <= ncat; ++c) {
      v.push_back(atlas::array::make_view<double, 2>(
          restart.fieldSet().field(fieldName(ciceName, c))));
    }
    return v;
  };
  std::vector<View> aicen = views("aicen"), vicen = views("vicen"), vsnon = views("vsnon");
  std::vector<std::vector<View>> tracerViews;
  for (const std::string & name : tracerNames) tracerViews.push_back(views(name));

  icecolumn::Column col;
  col.aicen = col.vicen = col.vsnon = std::vector<double>(ncat);
  col.tracers.assign(tracers.size(), std::vector<double>(ncat));
  auto get = [&](size_t i) {
    for (size_t n = 0; n < ncat; ++n) {
      col.aicen[n] = aicen[n](i, 0);
      col.vicen[n] = vicen[n](i, 0);
      col.vsnon[n] = vsnon[n](i, 0);
      for (size_t t = 0; t < tracers.size(); ++t) col.tracers[t][n] = tracerViews[t][n](i, 0);
    }
  };
  auto put = [&](size_t i) {
    for (size_t n = 0; n < ncat; ++n) {
      aicen[n](i, 0) = col.aicen[n];
      vicen[n](i, 0) = col.vicen[n];
      vsnon[n](i, 0) = col.vsnon[n];
      for (size_t t = 0; t < tracers.size(); ++t) tracerViews[t][n](i, 0) = col.tracers[t][n];
    }
  };

  // --- the grid and the increment
  const auto ghost = atlas::array::make_view<int, 1>(geom_.functionSpace().ghost());
  const auto lonlat = atlas::array::make_view<double, 2>(geom_.functionSpace().lonlat());
  const auto mask = atlas::array::make_view<double, 2>(geom_.fields().field("interp_mask"));
  const auto area = atlas::array::make_view<double, 2>(geom_.fields().field("area"));
  const size_t npts = ghost.size();
  // concentration, and thickness and snow depth as means over the ice; the last two
  // are 0 when they are not applied
  const auto da = atlas::array::make_view<double, 2>(
      increment.fieldSet().field("sea_ice_area_fraction"));
  auto optionalIncrement = [&](const std::string & name, bool apply) {
    std::vector<double> values(npts, 0.0);
    if (apply) {
      const auto view = atlas::array::make_view<double, 2>(increment.fieldSet().field(name));
      for (size_t i = 0; i < npts; ++i) values[i] = view(i, 0);
    }
    return values;
  };
  const std::vector<double> dh = optionalIncrement("sea_ice_thickness", params_.applyThickness);
  const std::vector<double> dhs = optionalIncrement("sea_ice_snow_thickness",
                                                    params_.applySnowDepth);

  // --- before anything changes: the model's empty-category values, the category
  //     bounds, and values on land (the writer sets land to 0)
  icecolumn::RestartScan scan(tracers.size());
  double onLand = 0.0;
  std::vector<double> background(2 * 3, 0.0);   // per hemisphere: area, ice and snow volume
  for (size_t i = 0; i < npts; ++i) {
    if (ghost(i)) continue;
    get(i);
    if (mask(i, 0) > 0.0) {
      scan.add(col, cfg);
      const size_t h = lonlat(i, 1) < 0.0 ? 3 : 0;
      for (size_t n = 0; n < ncat; ++n) {
        background[h] += col.aicen[n] * area(i, 0);
        background[h + 1] += col.vicen[n] * area(i, 0);
        background[h + 2] += col.vsnon[n] * area(i, 0);
      }
    } else {
      for (size_t n = 0; n < ncat; ++n) {
        onLand += (col.aicen[n] != 0.0) + (col.vicen[n] != 0.0) + (col.vsnon[n] != 0.0);
        for (const auto & tracer : col.tracers) onLand += tracer[n] != 0.0;
      }
    }
  }
  comm.allReduceInPlace(scan.seen().begin(), scan.seen().end(), eckit::mpi::max());
  comm.allReduceInPlace(onLand, eckit::mpi::sum());
  comm.allReduceInPlace(background.begin(), background.end(), eckit::mpi::sum());
  scan.finish(tracers);
  if (onLand > 0.0) {
    oops::Log::warning() << "PostProcessIce: " << input << " has " << onLand
                         << " non-zero per-category values on land; they will be overwritten as 0"
                         << std::endl;
  }

  // --- apply the increment, cell by cell
  // area, ice and snow volume, ice and snow heat (mean layer enthalpy times volume)
  // of category n
  typedef std::array<double, kQuantities> Quantities;
  auto quantities = [&](size_t n) {
    Quantities q = {col.aicen[n], col.vicen[n], col.vsnon[n], 0.0, 0.0};
    size_t nIce = 0, nSnow = 0;
    for (size_t t = 0; t < tracers.size(); ++t) {
      if (tracers[t].newIceRule == icecolumn::NewIceRule::iceEnthalpy) {
        q[3] += col.tracers[t][n] * col.vicen[n];
        ++nIce;
      } else if (tracers[t].newIceRule == icecolumn::NewIceRule::snowEnthalpy) {
        q[4] += col.tracers[t][n] * col.vsnon[n];
        ++nSnow;
      }
    }
    q[3] /= nIce;
    q[4] /= nSnow;
    return q;
  };
  // The budget of both hemispheres in one array, so that one reduction sums it over
  // the tasks: for each hemisphere the change of every quantity in every category,
  // then the counts.
  const size_t perHemisphere = ncat * kQuantities + kCounts;
  std::vector<double> budget(2 * perHemisphere, 0.0);
  auto change = [&](size_t hemisphere, size_t n, size_t q) -> double & {
    return budget[hemisphere * perHemisphere + n * kQuantities + q];
  };
  auto count = [&](size_t hemisphere, size_t c) -> double & {
    return budget[hemisphere * perHemisphere + ncat * kQuantities + c];
  };
  // the count `c` for increments of the sign of `increment`
  auto signCount = [&](size_t hemisphere, double increment, size_t c) -> double & {
    return count(hemisphere, kHemisphereCounts + (increment > 0.0 ? 0 : kSignCounts) + c);
  };
  // an increment too small to be applied counts as none
  auto zeroIfSmall = [&](double x) { return std::abs(x) > cfg.minIncrement ? x : 0.0; };
  std::vector<Quantities> before(ncat);
  std::string problem;                   // the first invalid result on this task
  for (size_t i = 0; i < npts && problem.empty(); ++i) {
    const icecolumn::Increment incr = {zeroIfSmall(da(i, 0)), zeroIfSmall(dh[i]),
                                       zeroIfSmall(dhs[i])};
    if (ghost(i) || mask(i, 0) <= 0.0
        || (incr.concentration == 0.0 && incr.thickness == 0.0 && incr.snowDepth == 0.0)) continue;
    const size_t h = lonlat(i, 1) < 0.0 ? 1 : 0;
    get(i);
    double total = 0.0;
    for (size_t n = 0; n < ncat; ++n) {
      before[n] = quantities(n);
      total += col.aicen[n];
    }
    if (incr.concentration != 0.0) {
      const double possible = std::min(1.0, std::max(0.0, total + incr.concentration)) - total;
      signCount(h, incr.concentration, kAreaAsked) += incr.concentration * area(i, 0);
      signCount(h, incr.concentration, kAreaPossible) += possible * area(i, 0);
    }
    signCount(h, incr.thickness, kIceAsked) += incr.thickness * total * area(i, 0);
    signCount(h, incr.snowDepth, kSnowAsked) += incr.snowDepth * total * area(i, 0);
    const icecolumn::Applied applied = icecolumn::applyIncrement(col, incr, cfg, tracers);
    if (!applied.changed) continue;
    const std::string invalid = icecolumn::invalid(col, cfg, tracers);
    if (!invalid.empty()) {
      std::ostringstream msg;
      msg << "PostProcessIce: invalid result at lon " << lonlat(i, 0) << " lat " << lonlat(i, 1)
          << ": " << invalid;
      problem = msg.str();
      continue;
    }
    put(i);
    count(h, kCellsModified) += 1.0;
    signCount(h, incr.thickness, kIceApplied) += applied.iceVolume * area(i, 0);
    signCount(h, incr.snowDepth, kSnowApplied) += applied.snowVolume * area(i, 0);
    for (size_t n = 0; n < ncat; ++n) {
      const Quantities after = quantities(n);
      for (size_t q = 0; q < kQuantities; ++q) {
        change(h, n, q) += (after[q] - before[n][q]) * area(i, 0);
      }
      signCount(h, incr.concentration, kAreaApplied) += (after[0] - before[n][0]) * area(i, 0);
      count(h, kCategoriesEmptied) += before[n][0] > 0.0 && after[0] == 0.0;
      count(h, kCategoriesCreated) += before[n][0] == 0.0 && after[0] > 0.0;
    }
  }
  // An invalid result stops the run on every task, with the message of the first task
  // that has one: a throw on that task alone would leave the others waiting in the
  // reduction below.
  size_t firstTask = problem.empty() ? comm.size() : comm.rank();
  comm.allReduceInPlace(firstTask, eckit::mpi::min());
  if (firstTask < comm.size()) {
    oops::mpi::broadcastString(comm, problem, firstTask);
    throw eckit::Exception(problem, Here());
  }
  comm.allReduceInPlace(budget.begin(), budget.end(), eckit::mpi::sum());

  // --- report: to the log, the test log and, when asked for, a file
  std::ostringstream report;
  report << std::setprecision(6);
  for (size_t h = 0; h < 2; ++h) {
    report << (h == 0 ? "north:" : "south:") << std::endl
           << "  cells modified: " << count(h, kCellsModified) << std::endl
           << "  categories emptied: " << count(h, kCategoriesEmptied) << std::endl
           << "  categories created: " << count(h, kCategoriesCreated) << std::endl;
    const char * const signNames[] = {"positive", "negative"};
    for (double sign : {1.0, -1.0}) {
      report << "  area change, " << signNames[sign < 0.0] << " increments (1e3 km2): asked "
             << signCount(h, sign, kAreaAsked) / 1e9
             << ", possible " << signCount(h, sign, kAreaPossible) / 1e9
             << ", applied " << signCount(h, sign, kAreaApplied) / 1e9 << std::endl;
    }
    for (double sign : {1.0, -1.0}) {
      if (params_.applyThickness) {
        report << "  ice volume change, " << signNames[sign < 0.0]
               << " thickness increments (km3): asked " << signCount(h, sign, kIceAsked) / 1e9
               << ", applied " << signCount(h, sign, kIceApplied) / 1e9 << std::endl;
      }
    }
    for (double sign : {1.0, -1.0}) {
      if (params_.applySnowDepth) {
        report << "  snow volume change, " << signNames[sign < 0.0]
               << " snow depth increments (km3): asked " << signCount(h, sign, kSnowAsked) / 1e9
               << ", applied " << signCount(h, sign, kSnowApplied) / 1e9 << std::endl;
      }
    }
    report << "  change:" << std::endl;
    Quantities totals = {};
    for (size_t q = 0; q < kQuantities; ++q) {
      report << "    " << kQuantityNames[q] << ": {by category: [";
      for (size_t n = 0; n < ncat; ++n) {
        report << (n > 0 ? ", " : "") << change(h, n, q) / kQuantityUnits[q];
        totals[q] += change(h, n, q);
      }
      report << "], total: " << totals[q] / kQuantityUnits[q] << "}" << std::endl;
    }
    // mean over the ice of the hemisphere: volume / area
    for (size_t q = 1; q <= 2; ++q) {
      const double area0 = background[3 * h], area1 = area0 + totals[0];
      const double mean0 = area0 > 0.0 ? background[3 * h + q] / area0 : 0.0;
      const double mean1 = area1 > 0.0 ? (background[3 * h + q] + totals[q]) / area1 : 0.0;
      report << (q == 1 ? "  mean ice thickness (m):" : "  mean snow depth (m):")
             << " background " << mean0 << ", change " << mean1 - mean0 << std::endl;
    }
  }
  oops::Log::info() << "PostProcessIce budget:" << std::endl;
  oops::Log::test() << "PostProcessIce budget:" << std::endl;
  std::istringstream lines(report.str());
  for (std::string line; std::getline(lines, line);) {   // the log cuts long strings
    oops::Log::info() << line << std::endl;
    oops::Log::test() << line << std::endl;
  }
  if (params_.budgetFile.value() != boost::none && comm.rank() == 0) {
    std::ofstream(*params_.budgetFile.value()) << report.str();
  }

  // --- write: a copy of the input restart with the per-category variables replaced
  eckit::LocalConfiguration writeConf;
  writeConf.set("output filename", params_.ciceRestart.value().output.value());
  writeConf.set("cice template", input);
  writeConf.set("date", increment.validTime().toString());
  restart.writeCice(writeConf);
}

}  // namespace soca
