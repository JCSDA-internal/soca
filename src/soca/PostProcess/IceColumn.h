/*
 * (C) Copyright 2026- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>
#include <vector>

// Applies analysis increments to the ice-thickness-category state of one grid
// cell of a CICE restart.

namespace soca {
namespace icecolumn {

// Icepack constants (icepack_parameters.F90). Icepack files named in the comments
// of the kernel are in Icepack's columnphysics directory.
constexpr double rhoi = 917.0;       // ice density (kg m-3)
constexpr double rhos = 330.0;       // snow density (kg m-3)
constexpr double rhow = 1026.0;      // sea water density (kg m-3)
constexpr double cp_ice = 2106.0;    // specific heat of fresh ice (J kg-1 K-1)
constexpr double cp_ocn = 4218.0;    // specific heat of sea water (J kg-1 K-1)
constexpr double Lfresh = 3.34e5;    // latent heat of melting of fresh ice (J kg-1)
constexpr double puny = 1.0e-11;     // CICE removes areas below this
constexpr double Tocnfrz = -1.8;     // freezing temperature used when a cell holds none (C)

// -----------------------------------------------------------------------------

/// Category bounds (m) as CICE computes them for kcatbound = 0 (icepack_init_itd in
/// icepack_itd.F90): the lower bound of each category, then infinity (the thickest
/// category is open).
std::vector<double> ciceCategoryBounds(int ncat);

/// How a concentration increment is shared between the categories of a cell that has ice.
enum class ConcentrationSplit {
  thinnestFirst,   // area is removed from the thinnest ice first and added as thin ice
  proportional     // every category gains or loses the same share of its area, so the
                   // mean thickness of the ice does not change
};

struct Config {
  std::vector<double> bounds;            // ncat + 1 values, see ciceCategoryBounds
  double minIncrement = 1.0e-6;          // increments at or below this are not applied
  double minConcentration = 1.0e-4;      // a smaller total concentration becomes open water
  ConcentrationSplit split = ConcentrationSplit::thinnestFirst;
  double newIceThickness = 0.2;          // m, thickness of ice created beside other ice
                                         // (thinnestFirst only). Ice created in a cell
                                         // without ice has the thickness of the thickness
                                         // increment, but not less than this
  double newIceSnowRatio = 0.0;          // snow depth / ice thickness on created ice, with the
                                         // snow depth increment in the same way
  double maxAddedIceThickness = 1.39;    // m, ice of category 2 and up gains area only if
                                         // thinner (thinnestFirst only); ice is not created
                                         // thicker than this, unless newIceThickness is larger
  double maxSnowRatio = 0.25;            // snow depth / ice thickness limit for created snow
  double maxThicknessFactor = 1.4;       // a thickness increment changes the thickness of a
                                         // category by this factor at most, up or down

  /// Throws std::invalid_argument when the values contradict each other.
  void check() const;
};

// -----------------------------------------------------------------------------

/// How the value of a tracer on new ice is found.
enum class NewIceRule {
  constant,             // Tracer::newIceValue
  sameAsEmpty,          // Tracer::emptyValue (snow grain tracers: the model's new-snow values)
  surfaceTemperature,   // the cell's freezing temperature
  iceEnthalpy,          // mushy enthalpy at the freezing temperature and Tracer::newIceSalinity
  snowEnthalpy          // snow at the freezing temperature; Tracer::newIceValue without snow
};

/// One per-category restart variable other than aicen, vicen, vsnon.
struct Tracer {
  std::string name;                 // restart variable, e.g. qice003
  NewIceRule newIceRule = NewIceRule::constant;
  double emptyValue = 0.0;          // value in a category without ice
  double newIceValue = 0.0;         // value on new ice (rule constant; snowEnthalpy: without snow)
  double newIceSalinity = 0.0;      // salinity of this layer on new ice (rule iceEnthalpy)
  bool ofSnow = false;              // a property of the snow: set again when a category
                                    // loses all its snow or gets its first snow
};

/// The name of a restart variable without its layer number: qice003 gives qice.
std::string stem(const std::string & name);

/// The tracer table for the per-category variables of a restart (aicen, vicen and
/// vsnon left out). Layer numbers and counts come from the names. `emptyValue` is 0 and
/// the snow-free enthalpy is -rhos*Lfresh; the caller replaces both with what the
/// restart holds. Throws std::invalid_argument for a variable without a rule.
std::vector<Tracer> makeTracers(const std::vector<std::string> & names);

// -----------------------------------------------------------------------------

/// The category state of one cell.
struct Column {
  std::vector<double> aicen, vicen, vsnon;       // [category], per cell area
  std::vector<std::vector<double>> tracers;      // [tracer][category], order of the table
};

/// Looks at the columns of a restart before anything is changed: finds what the
/// model keeps in categories without ice and on snow-free ice, and counts occupied
/// categories outside the category bounds.
class RestartScan {
 public:
  explicit RestartScan(size_t nTracers);
  void add(const Column & col, const Config & cfg);
  /// What was seen. Scans of several parallel tasks are merged by taking the
  /// element-wise maximum of this array on every task.
  std::vector<double> & seen() {return seen_;}
  /// Sets Tracer::emptyValue, and the snow-free value of the snow enthalpy, from what
  /// was seen. Throws std::runtime_error when a category lies outside the bounds
  /// or the empty categories do not agree on a value.
  void finish(std::vector<Tracer> & tracers) const;

 private:
  std::vector<double> seen_;
};

/// The analysis increment of one cell.
struct Increment {
  double concentration = 0.0;   // ice concentration
  double thickness = 0.0;       // mean ice thickness over the ice (m)
  double snowDepth = 0.0;       // mean snow depth over the ice (m)
};

/// What applyIncrement did to a column. Volumes are per cell area (m).
struct Applied {
  bool changed = false;         // false: the column is untouched
  double iceVolume = 0.0;       // change of ice volume by the thickness increment
  double snowVolume = 0.0;      // change of snow volume by the snow depth increment
};

/// Applies the increment: thickness and snow depth to the ice of the column as it
/// is, then concentration. Each part at or below Config::minIncrement in size is
/// left out. Ice created in a column without ice takes its thickness and snow depth
/// from the increment.
Applied applyIncrement(Column & col, const Increment & incr, const Config & cfg,
                       const std::vector<Tracer> & tracers);

/// Empty when CICE can start from this column; otherwise what is wrong with it.
std::string invalid(const Column & col, const Config & cfg,
                    const std::vector<Tracer> & tracers);

// -----------------------------------------------------------------------------
// Icepack formulas used for new ice

/// Salinity (ppt) of layer `layer` (1 = top) of `nLayers`: icepack_salinity_profile
/// at the layer's mid-depth, as in icepack_init_salinity (icepack_therm_shared.F90).
double newIceSalinity(int layer, int nLayers);

/// Enthalpy (J m-3) of mush at temperature T (C) and bulk salinity S (ppt):
/// icepack_enthalpy_mush, with the liquid fraction of icepack_mushy_liquid_fraction
/// (icepack_mushy_physics.F90).
double enthalpyMush(double T, double S);

/// Enthalpy (J m-3) of snow at temperature T (C), not above 0: icepack_enthalpy_snow
/// (icepack_mushy_physics.F90).
double snowEnthalpy(double T);

}  // namespace icecolumn
}  // namespace soca
