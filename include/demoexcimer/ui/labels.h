#pragma once

namespace demoexcimer {

const char* polarization_name(int polarization);
const char* drive_mode_name(int mode);
const char* boundary_mode_name(int boundary_mode);
const char* plot_mode_name(int plot_mode);
const char* ion_density_stop_name(int mode);
double ion_density_stop_threshold_cm3(int mode);

}  // namespace demoexcimer
