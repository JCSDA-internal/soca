/*
 * (C) Copyright 2025- UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>
#include <vector>

#include "eckit/config/LocalConfiguration.h"

#include "soca/Geometry/Geometry.h"
#include "soca/Increment/Increment.h"
#include "soca/PostProcess/PostProcessIce.h"
#include "oops/base/Variables.h"
#include "oops/mpi/mpi.h"
#include "oops/runs/Application.h"
#include "oops/util/DateTime.h"
#include "oops/util/Logger.h"

namespace soca {

class Postproc : public oops::Application {
 public:
  // -----------------------------------------------------------------------------

  explicit Postproc(const eckit::mpi::Comm & comm = oops::mpi::world())
    : Application(comm) {}
  static const std::string classname() {return "soca::Postproc";}

  // -----------------------------------------------------------------------------
  /// @brief Applies the sea-ice analysis increment to a CICE restart.
  ///
  /// Reads the increment and hands it to PostProcessIce, which reads the restart
  /// named in `postprocess ice: cice restart:`, applies the increment and writes
  /// the new restart. No background or analysis state is needed.
  int execute(const eckit::Configuration & fullConfig) const {
    const soca::Geometry geom(fullConfig.getSubConfiguration("geometry"),
                              this->getComm());

    // first, so that a mistake in the `postprocess ice` block stops the run at once
    const PostProcessIce ppIce(geom, fullConfig.getSubConfiguration("postprocess ice"));

    const eckit::LocalConfiguration incrConfig(fullConfig, "increment");
    const oops::Variables vars(std::vector<std::string>{
        "sea_ice_area_fraction", "sea_ice_thickness", "sea_ice_snow_thickness"});
    soca::Increment incr(geom, vars, util::DateTime(incrConfig.getString("date")));
    incr.read(incrConfig);
    oops::Log::test() << " Increment: " << incr << std::endl;

    ppIce.postprocess(incr);
    return 0;
  }

 private:
  // -----------------------------------------------------------------------------
  std::string appname() const {
    return "soca::Postproc";
  }
};

}  // namespace soca
