#pragma once

#include <memory>

#include "demoexcimer/backend/backend.h"

namespace demoexcimer {

// Forward-declared factory. Definition lives in src/backend/metal/metal_backend.mm
// and is built only on APPLE platforms.
std::unique_ptr<Backend> make_metal_backend();

}  // namespace demoexcimer
