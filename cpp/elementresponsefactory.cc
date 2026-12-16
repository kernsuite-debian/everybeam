// Copyright (C) 2022 ASTRON (Netherlands Institute for Radio Astronomy)
// SPDX-License-Identifier: GPL-3.0-or-later

// elementresponse.cc describes why ElementResponse::GetInstance is in this
// separate file.

#include "elementresponse.h"

#include <iostream>

#include "eep/eepgridelementresponse.h"
#include "hamaker/hamakerelementresponse.h"
#include "lobes/lobeselementresponse.h"
#include "lwa/lwaelementresponse.h"
#include "oskar/oskarelementresponse.h"
#include "skalowelementbeam/skalowelementresponse.h"
#include "options.h"

namespace everybeam {

std::shared_ptr<const ElementResponse> ElementResponse::GetInstance(
    const Options& options, const std::string& name) {
  switch (options.element_response_model) {
    case ElementResponseModel::kHamaker:
      return std::make_shared<HamakerElementResponse>(name);
    case ElementResponseModel::kHamakerLba:
      return std::make_shared<HamakerElementResponse>("LBA");
    case ElementResponseModel::kSkaLowFeko: {
      const std::filesystem::path search_path =
          options.coeff_path.empty()
              ? GetPath("skalow")
              : std::filesystem::path(options.coeff_path);
      return std::make_shared<SkaLowFekoElementResponse>(search_path.string(),
                                                         options.max_l);
    }
    case ElementResponseModel::kOSKARDipole:
      return std::make_shared<OSKARElementResponseDipole>();
    case ElementResponseModel::kOSKARDipoleCos:
      return std::make_shared<OSKARElementResponseDipoleCos>();
    case ElementResponseModel::kOSKARSphericalWave:
      return std::make_shared<OSKARElementResponseSphericalWave>();
    case ElementResponseModel::kLOBES:
      try {
        return LOBESElementResponse::GetInstance(name, options);
      } catch (const std::invalid_argument& e) {
        static bool first_time = true;
        if (first_time) {
          std::cout << "Creating LOBESElementResponse for station " << name
                    << " failed because: \n"
                    << e.what() << '\n'
                    << "Switching to HamakerElementResponse instead. Further "
                       "warnings of this type will be suppressed.\n";
          first_time = false;
        }
        return std::make_shared<HamakerElementResponse>(name);
      }
    case ElementResponseModel::kLwa:
      return LwaElementResponse::GetInstance(options);
    case ElementResponseModel::kGriddedEep:
      if (options.coeff_path.empty()) {
        throw std::runtime_error(
            "EEP grid element response model requires a path to the EEP "
            "grid file.");
      }
      return std::make_shared<EepGridElementResponse>(options.coeff_path);
    default:
      std::stringstream message;
      message << "The requested element response model '"
              << options.element_response_model << "' is not implemented.";
      throw std::runtime_error(message.str());
  }
}

}  // namespace everybeam
