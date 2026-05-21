#pragma once

#include <vector>

#include "demoexcimer/backend/backend.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/core/particle.h"
#include "demoexcimer/fields/poisson_grid.h"

namespace demoexcimer {

class CpuBackend final : public Backend {
public:
    const char* name() const override { return "cpu"; }

    void bind(std::vector<Particle>& particles, PoissonGrid& grid) override;
    void sync_to_device(HostDirty = HostDirty::All) override {}
    void sync_from_device(HostDirty = HostDirty::All) override {}

    void   deposit_charge_cic() override;
    double solve_poisson(bool periodic, int iterations, double omega) override;
    void   compute_e_field(bool periodic) override;
    double gather_and_push(double t_s, const FieldSystem& fields, double dt_s) override;
    double reduce_kinetic_energy_ev() override;

private:
    std::vector<Particle>* particles_ = nullptr;
    PoissonGrid* grid_ = nullptr;
};

}  // namespace demoexcimer
