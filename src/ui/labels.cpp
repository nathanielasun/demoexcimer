#include "demoexcimer/ui/labels.h"

#include "demoexcimer/core/params.h"

namespace demoexcimer {

const char* polarization_name(int polarization) {
    switch (polarization) {
        case 1: return "circular";
        case 2: return "elliptical";
        default: return "linear";
    }
}

const char* boundary_mode_name(int boundary_mode) {
    return boundary_mode == 1 ? "torus wrapped" : "static reflective";
}

const char* plot_mode_name(int plot_mode) {
    switch (plot_mode) {
        case 1: return "electron energy";
        case 2: return "ion density history";
        case 3: return "ionization rate";
        case 4: return "charge and potential";
        case 5: return "absorbed power";
        case 6: return "species populations";
        default: return "overview";
    }
}

const char* ion_density_stop_name(int mode) {
    switch (mode) {
        case 1: return "1e12 cm^-3";
        case 2: return "1e13 cm^-3";
        case 3: return "1e14 cm^-3";
        case 4: return "1e15 cm^-3";
        default: return "off";
    }
}

double ion_density_stop_threshold_cm3(int mode) {
    switch (mode) {
        case 1: return 1.0e12;
        case 2: return 1.0e13;
        case 3: return 1.0e14;
        case 4: return 1.0e15;
        default: return 0.0;
    }
}

const char* drive_mode_name(int mode) {
    return electric_drive_mode_name(static_cast<ElectricDriveMode>(mode));
}

}  // namespace demoexcimer
