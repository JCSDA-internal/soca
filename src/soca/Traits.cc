/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <string>

#include "oops/base/LinearModelBase.h"
#include "oops/base/ModelBase.h"
#include "oops/interface/LinearModel.h"
#include "oops/interface/Model.h"

#include "soca/LinearModel/OceanIceEmulator/LinearModelOceanIceEmulator.h"
#include "soca/Model/OceanIceEmulator/ModelOceanIceEmulator.h"
#include "soca/Traits.h"

namespace soca {

void Traits::registerModels() {
  static oops::ModelMaker<Traits, oops::interface::Model<Traits, ModelOceanIceEmulator> >
      makerSoca_("ModelOceanIceEmulator");
}

void Traits::registerLinearModels() {
  static oops::LinearModelMaker<Traits,
                                oops::interface::LinearModel<Traits, LinearModelOceanIceEmulator> >
      makerSocaTlm_("LinearModelOceanIceEmulator");
}

}  // namespace soca
