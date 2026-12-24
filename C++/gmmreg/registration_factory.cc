#include "gmmreg/registration_factory.h"

#include <memory>
#include <string>

#include "gmmreg/em_registration.h"
#include "gmmreg/grbf_registration.h"
#include "gmmreg/rigid_registration.h"
#include "gmmreg/tps_registration.h"

namespace gmmreg {

std::unique_ptr<RegistrationBase> RegistrationFactory::CreateInstance(const std::string& name) {
  RegistrationBase * instance = nullptr;
  if (name == "em_tps") {
    instance = new EmTpsRegistration();
  } else if (name == "em_grbf") {
    instance = new EmGrbfRegistration();
  } else if (name == "tps_l2") {
    instance = new TpsL2Registration();
  } else if (name == "tps_kc") {
    instance = new TpsKcRegistration();
  } else if (name == "grbf_l2") {
    instance = new GrbfL2Registration();
  } else if (name == "grbf_kc") {
    instance = new GrbfKcRegistration();
  } else if (name == "rigid") {
    instance = new RigidRegistration();
  }
  if (instance != nullptr) {
    return std::unique_ptr<RegistrationBase>(instance);
  } else {
    return nullptr;
  }
}

}  // namespace gmmreg
