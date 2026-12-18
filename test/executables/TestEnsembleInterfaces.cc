/*
 * (C) Copyright 2026 UCAR.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "eckit/config/LocalConfiguration.h"
#include "oops/mpi/mpi.h"
#include "oops/runs/Run.h"
#include "soca/Geometry/FmsInput.h"
#include "soca/Traits.h"
#include "test/interface/EnsembleInterfaces.h"

namespace soca {

class EnsembleInterfacesTest : public test::EnsembleInterfaces<Traits> {
 public:
  int execute(const eckit::Configuration & config) const override {
    // SOCA-specific: link input.nml once on all tasks before the test builds one Geometry per
    // ensemble task group, so that the groups do not race to replace it (see AnalysisPostproc).
    const eckit::LocalConfiguration geomConfig(config, "geometry");
    FmsInput fmsInput(oops::mpi::world(), geomConfig);
    fmsInput.updateNameList();
    return test::EnsembleInterfaces<Traits>::execute(config);
  }
};

}  // namespace soca

int main(int argc,  char ** argv) {
  oops::Run run(argc, argv);
  soca::EnsembleInterfacesTest tests;
  return run.execute(tests);
}
