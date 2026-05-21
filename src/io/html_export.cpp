#include <algorithm>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <ostream>
#include <string>

#include "demoexcimer/diag/diagnostics.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/ui/labels.h"
#include "demoexcimer/simulation.h"
#include "demoexcimer/core/species.h"

namespace demoexcimer {

namespace {

void write_stat_card(std::ostream& out, const char* label, double value, int precision) {
    out << "<div class=\"stat\"><b>" << label << "</b><span>"
        << std::fixed << std::setprecision(precision) << value
        << "</span></div>\n";
}

void write_param_row(std::ostream& out, const char* name, double value) {
    out << "<tr><td>" << name << "</td><td>"
        << std::setprecision(12) << value
        << "</td></tr>\n";
}

void write_distribution_section(std::ostream& out, const char* title,
                                const DistributionStats& stats) {
    out << "<section>\n<h2>" << title << "</h2>\n";
    out << "<div class=\"grid\">\n";
    write_stat_card(out, "Min", stats.min, 6);
    write_stat_card(out, "Max", stats.max, 6);
    write_stat_card(out, "Mean", stats.mean, 6);
    write_stat_card(out, "Std Dev", stats.stddev, 6);
    out << "</div>\n";

    const std::size_t max_count = std::max<std::size_t>(
        1,
        std::accumulate(stats.bins.begin(), stats.bins.end(), std::size_t{0},
            [](std::size_t current, const HistogramBin& bin) {
                return std::max(current, bin.count);
            }));

    constexpr double svg_w = 960.0;
    constexpr double svg_h = 220.0;
    constexpr double pad_l = 48.0;
    constexpr double pad_r = 16.0;
    constexpr double pad_t = 14.0;
    constexpr double pad_b = 30.0;
    const double chart_w = svg_w - pad_l - pad_r;
    const double chart_h = svg_h - pad_t - pad_b;
    const double bar_gap = 1.0;
    const double bar_w = stats.bins.empty()
        ? chart_w
        : chart_w / static_cast<double>(stats.bins.size());

    out << "<svg viewBox=\"0 0 " << svg_w << ' ' << svg_h << "\" role=\"img\">\n"
        << "<line class=\"axis\" x1=\"" << pad_l << "\" y1=\"" << (pad_t + chart_h)
        << "\" x2=\"" << (pad_l + chart_w) << "\" y2=\"" << (pad_t + chart_h) << "\"/>\n"
        << "<line class=\"axis\" x1=\"" << pad_l << "\" y1=\"" << pad_t
        << "\" x2=\"" << pad_l << "\" y2=\"" << (pad_t + chart_h) << "\"/>\n";

    for (std::size_t i = 0; i < stats.bins.size(); ++i) {
        const auto& bin = stats.bins[i];
        const double h = chart_h * static_cast<double>(bin.count) /
            static_cast<double>(max_count);
        const double x = pad_l + static_cast<double>(i) * bar_w;
        const double y = pad_t + chart_h - h;
        out << "<rect class=\"bar\" x=\"" << x << "\" y=\"" << y
            << "\" width=\"" << std::max(0.0, bar_w - bar_gap)
            << "\" height=\"" << h << "\"><title>"
            << std::setprecision(6) << bin.low << " to " << bin.high
            << ": " << bin.count << "</title></rect>\n";
    }

    out << "<text class=\"tick\" x=\"" << pad_l << "\" y=\"" << (svg_h - 8)
        << "\">" << std::setprecision(6) << stats.min << "</text>\n"
        << "<text class=\"tick\" text-anchor=\"end\" x=\"" << (pad_l + chart_w)
        << "\" y=\"" << (svg_h - 8) << "\">" << stats.max << "</text>\n"
        << "</svg>\n";

    out << "<table>\n<tr><th>Bin</th><th>Low</th><th>High</th><th>Count</th></tr>\n";
    for (std::size_t i = 0; i < stats.bins.size(); ++i) {
        const auto& bin = stats.bins[i];
        out << "<tr><td>" << i << "</td><td>"
            << std::setprecision(10) << bin.low
            << "</td><td>" << bin.high
            << "</td><td>" << bin.count
            << "</td></tr>\n";
    }
    out << "</table>\n</section>\n";
}

}  // namespace

bool Simulation::export_statistics_page(const std::string& html_path,
                                        const std::string& csv_path,
                                        std::string& error) {
    compute_diagnostics();

    std::ofstream csv{csv_path};
    if (!csv) {
        error = "could not write " + csv_path;
        return false;
    }

    csv << "index,species,charge_state,weight,x_m,y_m,z_m,vx_m_s,vy_m_s,vz_m_s,"
        << "charge_c,mass_kg,kinetic_energy_ev\n";
    csv << std::setprecision(16);
    for (std::size_t i = 0; i < particles.size(); ++i) {
        const auto& p = particles[i];
        csv << i << ','
            << species_name(p.species) << ','
            << charge_state_for_species(p.species) << ','
            << p.weight << ','
            << p.pos_m.x << ','
            << p.pos_m.y << ','
            << 0.0 << ','
            << p.vel_m_s.x << ','
            << p.vel_m_s.y << ','
            << p.vel_m_s.z << ','
            << charge_for_species(p.species) << ','
            << mass_for_species(p.species) << ','
            << p.kinetic_energy_ev << '\n';
    }
    if (!csv) {
        error = "failed while writing " + csv_path;
        return false;
    }

    std::ofstream html{html_path};
    if (!html) {
        error = "could not write " + html_path;
        return false;
    }

    html << "<!doctype html>\n"
         << "<html lang=\"en\">\n"
         << "<head>\n"
         << "<meta charset=\"utf-8\">\n"
         << "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n"
         << "<title>Krypton Plasma PIC-MCC Statistics</title>\n"
         << "<style>\n"
         << "body{margin:0;font:14px/1.45 -apple-system,BlinkMacSystemFont,Segoe UI,sans-serif;"
         << "background:#f6f7f9;color:#17202a}main{max-width:1120px;margin:0 auto;padding:28px}"
         << "h1{font-size:28px;margin:0 0 6px}h2{font-size:18px;margin:26px 0 10px}"
         << ".meta{color:#51606f;margin:0 0 20px}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:10px}"
         << ".stat{background:#fff;border:1px solid #d9dee7;border-radius:8px;padding:12px}"
         << ".stat b{display:block;font-size:12px;color:#627084;text-transform:uppercase;letter-spacing:.04em}"
         << ".stat span{font-size:20px;font-variant-numeric:tabular-nums}"
         << "section{background:#fff;border:1px solid #d9dee7;border-radius:8px;padding:16px;margin-top:16px}"
         << "svg{width:100%;height:220px;border:1px solid #e3e7ef;background:#fbfcfe}"
         << "table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}"
         << "th,td{border-bottom:1px solid #edf0f5;text-align:right;padding:6px 8px}th:first-child,td:first-child{text-align:left}"
         << ".bar{fill:#2563eb}.axis{stroke:#9aa6b2;stroke-width:1}.tick{fill:#52606d;font-size:11px}"
         << "</style>\n"
         << "</head>\n<body>\n<main>\n";

    html << "<h1>Krypton Plasma PIC-MCC Statistics</h1>\n"
         << "<p class=\"meta\">Exported at simulation time "
         << format_double(time, 8)
         << " s. Raw weighted particle samples are in <a href=\""
         << csv_path << "\">" << csv_path << "</a>.</p>\n";

    html << "<div class=\"grid\">\n";
    write_stat_card(html, "Superparticles", static_cast<double>(particles.size()), 0);
    write_stat_card(html, "Neutral Kr Density m^-3", diagnostics.neutral_density_m3, 6);
    write_stat_card(html, "Ion Density cm^-3", diagnostics.ion_density_cm3, 6);
    write_stat_card(html, "Electron Temp eV", diagnostics.electron_temperature_ev, 6);
    write_stat_card(html, "Ionization Rate cm^-3 s^-1", diagnostics.ionization_rate_cm3_s, 6);
    write_stat_card(html, "Absorbed Power W m^-3", diagnostics.absorbed_power_density_w_m3, 6);
    html << "</div>\n";

    write_distribution_section(html, "Electron Energy Distribution eV",
                                diagnostics.electron_energy_distribution);
    write_distribution_section(html, "Ion Energy Distribution eV",
                                diagnostics.ion_energy_distribution);

    html << "<section>\n<h2>Plasma Parameters</h2>\n<table>\n"
         << "<tr><th>Parameter</th><th>Value</th></tr>\n";
    write_param_row(html, "domain_width_um", plasma_params.domain_width_um);
    write_param_row(html, "domain_height_um", plasma_params.domain_height_um);
    write_param_row(html, "slab_thickness_um", plasma_params.slab_thickness_um);
    write_param_row(html, "dt_s", plasma_params.dt_s);
    write_param_row(html, "pressure_pa", plasma_params.pressure_pa);
    write_param_row(html, "gas_temperature_k", plasma_params.gas_temperature_k);
    write_param_row(html, "seed_electron_temperature_ev",
                    plasma_params.seed_electron_temperature_ev);
    write_param_row(html, "superparticle_weight", plasma_params.superparticle_weight);
    write_param_row(html, "microwave_frequency_hz", plasma_params.microwave_frequency_hz);
    write_param_row(html, "microwave_e0_v_m", plasma_params.microwave_e0_v_m);
    html << "<tr><td>polarization</td><td>"
         << polarization_name(params.polarization)
         << "</td></tr>\n"
         << "<tr><td>boundary_mode</td><td>"
         << boundary_mode_name(params.boundary_mode)
         << "</td></tr>\n"
         << "<tr><td>ion_density_stop</td><td>"
         << ion_density_stop_name(params.ion_density_stop_mode)
         << "</td></tr>\n";
    write_param_row(html, "neutral_density_cm^-3", diagnostics.neutral_density_m3 * 1.0e-6);
    write_param_row(html, "N_Kr_neutral_total",     diagnostics.neutral_count);
    write_param_row(html, "N_electrons_weighted",   diagnostics.species[Species::Electron]);
    write_param_row(html, "N_Kr_neutral_weighted",  diagnostics.species[Species::NeutralKr]);
    write_param_row(html, "N_Kr_ion_1_weighted",    diagnostics.species[Species::KrIon1]);
    write_param_row(html, "N_Kr_ion_2_weighted",    diagnostics.species[Species::KrIon2]);
    write_param_row(html, "N_Kr_ion_3_weighted",    diagnostics.species[Species::KrIon3]);
    write_param_row(html, "N_Kr_ion_4_weighted",    diagnostics.species[Species::KrIon4]);
    write_param_row(html, "N_Kr_ion_5_weighted",    diagnostics.species[Species::KrIon5]);
    write_param_row(html, "N_Kr_total_weighted",    diagnostics.total_krypton_weight);
    write_param_row(html, "electron_energy_max_ev", diagnostics.electron_energy_max_ev);
    write_param_row(html, "invalid_species_count",  static_cast<double>(diagnostics.invalid_species_count));
    write_param_row(html, "nonfinite_particle_count",
        static_cast<double>(diagnostics.nonfinite_particle_count));
    write_param_row(html, "particle_growth_count",
        static_cast<double>(diagnostics.particle_growth_count));
    write_param_row(html, "particle_coalescence_count",
        static_cast<double>(diagnostics.particle_coalescence_count));
    write_param_row(html, "charge_balance_error",   diagnostics.charge_balance_error());
    write_param_row(html, "last_ionized_weight_q1",
        diagnostics.last_ionized_weight_by_channel[0]);
    write_param_row(html, "last_ionized_weight_q2",
        diagnostics.last_ionized_weight_by_channel[1]);
    write_param_row(html, "last_ionized_weight_q3",
        diagnostics.last_ionized_weight_by_channel[2]);
    write_param_row(html, "last_ionized_weight_q4",
        diagnostics.last_ionized_weight_by_channel[3]);
    write_param_row(html, "last_ionized_weight_q5",
        diagnostics.last_ionized_weight_by_channel[4]);
    write_param_row(html, "cumulative_ionized_weight_q1",
        diagnostics.cumulative_ionized_weight_by_channel[0]);
    write_param_row(html, "cumulative_ionized_weight_q2",
        diagnostics.cumulative_ionized_weight_by_channel[1]);
    write_param_row(html, "cumulative_ionized_weight_q3",
        diagnostics.cumulative_ionized_weight_by_channel[2]);
    write_param_row(html, "cumulative_ionized_weight_q4",
        diagnostics.cumulative_ionized_weight_by_channel[3]);
    write_param_row(html, "cumulative_ionized_weight_q5",
        diagnostics.cumulative_ionized_weight_by_channel[4]);
    write_param_row(html, "cumulative_ionizations_q1",
        static_cast<double>(diagnostics.cumulative_ionization_events_by_channel[0]));
    write_param_row(html, "cumulative_ionizations_q2",
        static_cast<double>(diagnostics.cumulative_ionization_events_by_channel[1]));
    write_param_row(html, "cumulative_ionizations_q3",
        static_cast<double>(diagnostics.cumulative_ionization_events_by_channel[2]));
    write_param_row(html, "cumulative_ionizations_q4",
        static_cast<double>(diagnostics.cumulative_ionization_events_by_channel[3]));
    write_param_row(html, "cumulative_ionizations_q5",
        static_cast<double>(diagnostics.cumulative_ionization_events_by_channel[4]));
    write_param_row(html, "poisson_grid_cols", plasma_params.grid_cols);
    write_param_row(html, "poisson_grid_rows", plasma_params.grid_rows);
    write_param_row(html, "poisson_delta_v", diagnostics.poisson_delta_v);
    write_param_row(html, "charge_density_min_c_m^-3", diagnostics.charge_density_min_c_m3);
    write_param_row(html, "charge_density_max_c_m^-3", diagnostics.charge_density_max_c_m3);
    write_param_row(html, "potential_min_v", diagnostics.potential_min_v);
    write_param_row(html, "potential_max_v", diagnostics.potential_max_v);
    html << "</table>\n</section>\n";

    html << "<section>\n<h2>Density Bands</h2>\n<table>\n"
         << "<tr><th>Band</th><th>Ion Density cm^-3</th></tr>\n";
    for (double threshold : {1.0e12, 1.0e13, 1.0e14, 1.0e15}) {
        html << "<tr><td>target</td><td>"
             << std::setprecision(6) << threshold
             << "</td></tr>\n";
    }
    html << "</table>\n</section>\n</main>\n</body>\n</html>\n";

    if (!html) {
        error = "failed while writing " + html_path;
        return false;
    }
    return true;
}

}  // namespace demoexcimer
