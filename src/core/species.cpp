#include "demoexcimer/core/species.h"

#include <limits>

#include "demoexcimer/core/constants.h"

namespace demoexcimer {

bool is_valid_species(Species species) {
    const int value = static_cast<int>(species);
    return value >= 0 && value < kSpeciesCount;
}

bool is_krypton_species(Species species) {
    return is_valid_species(species) && species != Species::Electron;
}

bool is_charged_krypton_ion(Species species) {
    return charge_state_for_species(species) > 0;
}

double charge_for_species(Species species) {
    switch (species) {
        case Species::Electron:  return -ELEMENTARY_CHARGE;
        case Species::NeutralKr: return 0.0;
        case Species::KrIon1:    return 1.0 * ELEMENTARY_CHARGE;
        case Species::KrIon2:    return 2.0 * ELEMENTARY_CHARGE;
        case Species::KrIon3:    return 3.0 * ELEMENTARY_CHARGE;
        case Species::KrIon4:    return 4.0 * ELEMENTARY_CHARGE;
        case Species::KrIon5:    return 5.0 * ELEMENTARY_CHARGE;
    }
    return 0.0;
}

int charge_state_for_species(Species species) {
    switch (species) {
        case Species::Electron:  return -1;
        case Species::NeutralKr: return  0;
        case Species::KrIon1:    return  1;
        case Species::KrIon2:    return  2;
        case Species::KrIon3:    return  3;
        case Species::KrIon4:    return  4;
        case Species::KrIon5:    return  5;
    }
    return 0;
}

double mass_for_species(Species species) {
    // All Kr ions share the neutral mass; the lost electron mass is negligible
    // (m_e / m_Kr ~ 6.5e-6). Refine when quantum-level energetics get added.
    return species == Species::Electron ? ELECTRON_MASS : KRYPTON_ION_MASS;
}

Species species_from_krypton_charge_state(int charge_state) {
    switch (charge_state) {
        case 0: return Species::NeutralKr;
        case 1: return Species::KrIon1;
        case 2: return Species::KrIon2;
        case 3: return Species::KrIon3;
        case 4: return Species::KrIon4;
        case 5: return Species::KrIon5;
    }
    return Species::KrIon5;
}

Species next_ionized_species(Species species) {
    const int charge_state = charge_state_for_species(species);
    if (charge_state < 0 || charge_state >= kKryptonMaxChargeState) {
        return species;
    }
    return species_from_krypton_charge_state(charge_state + 1);
}

double ionization_threshold_ev_for_species(Species species) {
    switch (species) {
        case Species::NeutralKr: return KR_IONIZATION_EV_1;
        case Species::KrIon1:    return KR_IONIZATION_EV_2;
        case Species::KrIon2:    return KR_IONIZATION_EV_3;
        case Species::KrIon3:    return KR_IONIZATION_EV_4;
        case Species::KrIon4:    return KR_IONIZATION_EV_5;
        case Species::KrIon5:
        case Species::Electron:
            break;
    }
    return std::numeric_limits<double>::infinity();
}

const char* species_name(Species species) {
    switch (species) {
        case Species::Electron:  return "electron";
        case Species::NeutralKr: return "Kr";
        case Species::KrIon1:    return "Kr+";
        case Species::KrIon2:    return "Kr2+";
        case Species::KrIon3:    return "Kr3+";
        case Species::KrIon4:    return "Kr4+";
        case Species::KrIon5:    return "Kr5+";
    }
    return "?";
}

const char* species_symbol(Species species) {
    switch (species) {
        case Species::Electron:  return "e-";
        case Species::NeutralKr: return "Kr";
        case Species::KrIon1:    return "Kr+";
        case Species::KrIon2:    return "Kr2+";
        case Species::KrIon3:    return "Kr3+";
        case Species::KrIon4:    return "Kr4+";
        case Species::KrIon5:    return "Kr5+";
    }
    return "?";
}

}  // namespace demoexcimer
