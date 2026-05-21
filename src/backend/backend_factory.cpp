#include "demoexcimer/backend/backend.h"
#include "demoexcimer/backend/cpu_backend.h"

#ifdef DEMOEXCIMER_HAVE_METAL
namespace demoexcimer { std::unique_ptr<Backend> make_metal_backend(); }
#endif

namespace demoexcimer {

std::unique_ptr<Backend> make_backend(BackendKind kind) {
    switch (kind) {
        case BackendKind::Cpu:
            return std::make_unique<CpuBackend>();
        case BackendKind::Metal:
#ifdef DEMOEXCIMER_HAVE_METAL
            return make_metal_backend();
#else
            return nullptr;
#endif
    }
    return nullptr;
}

bool backend_available(BackendKind kind) {
    switch (kind) {
        case BackendKind::Cpu: return true;
        case BackendKind::Metal:
#ifdef DEMOEXCIMER_HAVE_METAL
            return true;
#else
            return false;
#endif
    }
    return false;
}

const char* backend_kind_name(BackendKind kind) {
    switch (kind) {
        case BackendKind::Cpu:   return "cpu";
        case BackendKind::Metal: return "metal";
    }
    return "unknown";
}

}  // namespace demoexcimer
