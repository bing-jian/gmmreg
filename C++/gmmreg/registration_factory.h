#ifndef GMMREG_REGISTRATION_FACTORY_H_
#define GMMREG_REGISTRATION_FACTORY_H_

#include <memory>
#include <string>

#include "gmmreg/registration_base.h"

namespace gmmreg {

class GmmregFactory {
 public:
    static std::unique_ptr<Base> CreateInstance(const std::string& name);
};

}  // namespace gmmreg

#endif  // GMMREG_REGISTRATION_FACTORY_H_
