#pragma once

namespace demoexcimer {

// Tracked particle species. The integer values are wire-format for Metal
// kernels and HDF5 columns; do not renumber without updating those.
enum class Species {
    Electron  = 0,  // q = -e,  m = m_e
    NeutralKr = 1,  // q =  0,  m ~ m_Kr
    KrIon1    = 2,  // Kr+,    q = +e,   m ~ m_Kr
    KrIon2    = 3,  // Kr++,   q = +2e,  m ~ m_Kr
    KrIon3    = 4,  // Kr3+,   q = +3e,  m ~ m_Kr
    KrIon4    = 5,  // Kr4+,   q = +4e,  m ~ m_Kr
    KrIon5    = 6   // Kr5+,   q = +5e,  m ~ m_Kr
};

inline constexpr int kKryptonMaxChargeState = 5;
inline constexpr int kKryptonChargeStateCount = kKryptonMaxChargeState + 1;  // Kr0..Kr5+
inline constexpr int kIonizationChannelCount = kKryptonMaxChargeState;       // 0->1 through 4->5
inline constexpr int kSpeciesCount = 1 + kKryptonChargeStateCount;

struct NeutralKrBackground {
    double density_m3 = 0.0;
    double pressure_pa = 101325.0;
    double temperature_k = 300.0;
};

bool   is_valid_species(Species species);
bool   is_krypton_species(Species species);
bool   is_charged_krypton_ion(Species species);
double charge_for_species(Species species);
int    charge_state_for_species(Species species);   // -1 for e-, 0 for Kr, +1..+5 for ions
double mass_for_species(Species species);
Species species_from_krypton_charge_state(int charge_state);
Species next_ionized_species(Species species);
double ionization_threshold_ev_for_species(Species species);
const char* species_name(Species species);
const char* species_symbol(Species species);

}  // namespace demoexcimer
