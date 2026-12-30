#include "gmmreg/registration_factory.h"

#include <memory>
#include <string>

#include "gmmreg/em_registration.h"
#include "gmmreg/grbf_registration.h"
#include "gmmreg/rigid_registration.h"
#include "gmmreg/tps_registration.h"

namespace gmmreg {

std::unique_ptr<RegistrationBase> RegistrationFactory::CreateInstance(const std::string& name) {
  if (name == "em_tps") return std::make_unique<EmTpsRegistration>();
  if (name == "em_grbf") return std::make_unique<EmGrbfRegistration>();
  if (name == "tps_l2") return std::make_unique<TpsL2Registration>();
  if (name == "tps_kc") return std::make_unique<TpsKcRegistration>();
  if (name == "grbf_l2") return std::make_unique<GrbfL2Registration>();
  if (name == "grbf_kc") return std::make_unique<GrbfKcRegistration>();
  if (name == "rigid") return std::make_unique<RigidRegistration>();
  return nullptr;
}

}  // namespace gmmreg
