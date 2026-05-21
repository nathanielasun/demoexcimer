#pragma once

namespace demoexcimer {

inline constexpr double PI = 3.141592653589793238462643383279502884;
inline constexpr double ELEMENTARY_CHARGE = 1.602176634e-19;
inline constexpr double ELECTRON_MASS = 9.1093837015e-31;
inline constexpr double ATOMIC_MASS_UNIT = 1.66053906660e-27;
inline constexpr double KRYPTON_ION_MASS = 83.798 * ATOMIC_MASS_UNIT;
inline constexpr double BOLTZMANN = 1.380649e-23;
inline constexpr double VACUUM_PERMITTIVITY = 8.8541878128e-12;
inline constexpr double PHYSICAL_C = 299792458.0;
// Krypton successive ionization energies from NIST atomic data, in eV. Used as
// electron-impact thresholds for Kr -> Kr+ through Kr4+ -> Kr5+.
// The legacy name KR_IONIZATION_EV is kept as an alias for the first channel.
inline constexpr double KR_IONIZATION_EV_1 = 13.9996055;
inline constexpr double KR_IONIZATION_EV_2 = 24.35984;
inline constexpr double KR_IONIZATION_EV_3 = 36.950;
inline constexpr double KR_IONIZATION_EV_4 = 52.5;
inline constexpr double KR_IONIZATION_EV_5 = 64.7;
inline constexpr double KR_IONIZATION_EV   = KR_IONIZATION_EV_1;
inline constexpr double KR_EXCITATION_EV = 10.6;

}  // namespace demoexcimer
