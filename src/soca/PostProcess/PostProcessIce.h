/*
 * (C) Copyright 2025- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>
#include <vector>

#include "eckit/config/Configuration.h"
#include "oops/util/parameters/OptionalParameter.h"
#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/Parameters.h"
#include "oops/util/parameters/ParameterTraits.h"
#include "oops/util/parameters/RequiredParameter.h"

#include "soca/PostProcess/IceColumn.h"

namespace soca {
class Geometry;
class Increment;

struct ConcentrationSplitParameterTraitsHelper {
  typedef icecolumn::ConcentrationSplit EnumType;
  static constexpr char enumTypeName[] = "ConcentrationSplit";
  static constexpr util::NamedEnumerator<EnumType> namedValues[] = {
    {EnumType::thinnestFirst, "thinnest first"}, {EnumType::proportional, "proportional"}
  };
};

}  // namespace soca

namespace oops {

template <>
struct ParameterTraits<soca::icecolumn::ConcentrationSplit> :
    public EnumParameterTraits<soca::ConcentrationSplitParameterTraitsHelper> {};

}  // namespace oops

namespace soca {

/// Applies the sea-ice analysis increment to a per-category CICE restart.
///
/// Reads the restart, changes only the cells that have an increment, checks
/// them, reports the budget and writes the restart. The rules live in the
/// column kernel (IceColumn.h) and are described in README.md.
class PostProcessIce {
 public:
  class CiceRestartParameters : public oops::Parameters {
    OOPS_CONCRETE_PARAMETERS(CiceRestartParameters, oops::Parameters)

   public:
    oops::RequiredParameter<std::string> input{"input",
      "CICE restart of the background. Its variables that are not per-category are copied "
      "to the output unchanged.", this};
    oops::RequiredParameter<std::string> output{"output", "CICE restart to write.", this};
  };

  class Parameters : public oops::Parameters {
    OOPS_CONCRETE_PARAMETERS(Parameters, oops::Parameters)

   public:
    oops::RequiredParameter<CiceRestartParameters> ciceRestart{"cice restart", this};
    oops::OptionalParameter<std::vector<double>> bounds{"category bounds",
      "Lower thickness bound of each category (m). Default: CICE's own formula for the "
      "number of categories in the restart (kcatbound = 0).", this};
    oops::Parameter<double> minIncrement{"min increment",
      "Increments at or below this size are not applied.", 1.0e-6, this};
    oops::Parameter<double> minConcentration{"min concentration",
      "A cell whose concentration would be below this becomes open water.", 1.0e-4, this};
    oops::Parameter<icecolumn::ConcentrationSplit> split{"concentration split",
      "How a concentration increment is shared between the categories of a cell with ice: "
      "`thinnest first` removes the thinnest ice first and adds thin ice; `proportional` "
      "changes every category by the same share of its area.",
      icecolumn::ConcentrationSplit::thinnestFirst, this};
    oops::Parameter<double> newIceThickness{"new ice thickness",
      "Thickness (m) of ice created in category 1.", 0.2, this};
    oops::Parameter<double> newIceSnowRatio{"new ice snow ratio",
      "Snow depth on created ice, as a fraction of its thickness.", 0.0, this};
    oops::Parameter<double> maxAddedIceThickness{"max thickness of added ice",
      "Added area takes the thickness of the thinnest ice in the cell when that ice is in "
      "category 1 or not thicker than this (m); otherwise new ice is created.", 1.39, this};
    oops::Parameter<double> maxSnowRatio{"max snow to ice thickness ratio",
      "Limit for snow created by the post-processing.", 0.25, this};
    oops::Parameter<bool> applyThickness{"apply thickness increment",
      "Apply the increment of sea_ice_thickness as well.", false, this};
    oops::Parameter<bool> applySnowDepth{"apply snow depth increment",
      "Apply the increment of sea_ice_snow_thickness as well.", false, this};
    oops::Parameter<double> maxThicknessFactor{"max thickness factor",
      "A thickness increment makes a category thicker or thinner by this factor at most.",
      1.4, this};
    oops::OptionalParameter<std::string> budgetFile{"budget file",
      "YAML file to write the budget to.", this};
  };

  PostProcessIce(const Geometry & geom, const eckit::Configuration & conf);

  /// The variables the increment must hold: sea_ice_area_fraction, and
  /// sea_ice_thickness and sea_ice_snow_thickness when they are applied.
  std::vector<std::string> incrementVariables() const;

  /// Applies `increment` to the restart `cice restart: input` and writes
  /// `cice restart: output`.
  void postprocess(const Increment & increment) const;

 private:
  const Geometry & geom_;
  Parameters params_;
};

}  // namespace soca
