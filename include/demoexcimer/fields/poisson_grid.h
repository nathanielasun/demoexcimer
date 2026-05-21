#pragma once

#include <cstddef>
#include <vector>

#include "demoexcimer/core/math.h"

namespace demoexcimer {

struct PoissonGrid {
    int cols = 33;
    int rows = 33;
    double width_m = 1.0e-6;
    double height_m = 1.0e-6;
    double thickness_m = 1.0e-6;
    std::vector<double> rho_c_m3;
    std::vector<double> phi_v;
    std::vector<double> ex_v_m;
    std::vector<double> ey_v_m;

    void configure(int cols_, int rows_, double width_m_, double height_m_, double thickness_m_);

    std::size_t index(int ix, int iy) const {
        return static_cast<std::size_t>(iy) * static_cast<std::size_t>(cols) +
            static_cast<std::size_t>(ix);
    }
    double dx() const;
    double dy() const;
    double node_volume() const;

    void clear_charge();
    void set_field_periodic(bool periodic) { field_periodic_ = periodic; }
    bool periodic_fields() const { return field_periodic_; }
    void deposit_charge_cic(const Vec2& pos_m, double charge_c, bool periodic = false);

    // Drop cached φ/E when the Poisson boundary mode changes (reflective ↔ torus).
    // Torus solves subtract mean ρ; reusing a reflective φ guess applies that
    // correction on top of the wrong potential and corrupts gathered E fields.
    void invalidate_poisson_solver_state();

    // Returns true when φ/E were zeroed because the boundary mode changed.
    bool prepare_poisson_solve(bool periodic);

    struct ElectrodeConfig {
        bool enabled = false;
        int left_col = 0;
        int right_col = -1;
        double left_phi_v = 0.0;
        double right_phi_v = 0.0;
    };

    double solve_potential(bool periodic, int iterations, double omega);
    double solve_potential(bool periodic, int iterations, double omega,
                           const ElectrodeConfig& electrodes);
    void compute_electric_field(bool periodic);
    Vec2 field_at(const Vec2& pos_m) const;
    Vec2 field_at(const Vec2& pos_m, bool periodic) const;

private:
    bool field_periodic_ = false;
    int poisson_boundary_mode_ = -1;
};

}  // namespace demoexcimer
