#ifdef __APPLE__
#define GL_SILENCE_DEPRECATION
#endif

#include "demoexcimer/ui/view.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

#include <FL/Fl.H>
#include <FL/gl.h>
#include <FL/gl_draw.H>

#include "demoexcimer/core/constants.h"
#include "demoexcimer/diag/diagnostics.h"
#include "demoexcimer/core/math.h"
#include "demoexcimer/fields/poisson_grid.h"
#include "demoexcimer/ui/labels.h"
#include "demoexcimer/core/species.h"

namespace demoexcimer {

View::View(int x, int y, int w, int h, const char* label)
    : Fl_Gl_Window{x, y, w, h, label}, sim_{w, h}
{
    // No depth buffer requested: rendering is pure 2D ortho with
    // glDisable(GL_DEPTH_TEST). Requesting FL_DEPTH on macOS 26 SDK + FLTK 1.4
    // triggers a benign but noisy "Inconsistent set of values to create
    // NSBitmapImageRep" warning during AppKit pixel-format negotiation.
    mode(FL_RGB | FL_DOUBLE);
    last_time_ = seconds_now();
}

void View::draw() {
    if (!valid()) {
        setup_opengl();
    }

    update_fps();

    glClearColor(0.06f, 0.06f, 0.075f, 1.0f);
    glClear(GL_COLOR_BUFFER_BIT);

    draw_background();
    if (view_.show_charge_heatmap) {
        draw_charge_heatmap();
    }
    if (view_.show_field_overlay) {
        draw_field_overlay();
    }
    draw_particles();

    if (sim_.params.show_plots) {
        draw_plots();
    }
    draw_text_overlay();
}

void View::resize(int x, int y, int w, int h) {
    Fl_Gl_Window::resize(x, y, w, h);
    sim_.resize_world(w, h);
    valid(0);
}

void View::setup_opengl() {
    glViewport(0, 0, pixel_w(), pixel_h());
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(0.0, w(), h(), 0.0, -1.0, 1.0);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_POINT_SMOOTH);
    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glPointSize(6.0f);
}

void View::update_fps() {
    double now = seconds_now();
    double dt = now - last_time_;
    last_time_ = now;
    frame_accum_time_ += dt;
    frame_count_++;
    if (frame_accum_time_ >= 0.5) {
        sim_.diagnostics.fps = frame_count_ / frame_accum_time_;
        frame_accum_time_ = 0.0;
        frame_count_ = 0;
    }
}

void View::draw_background() {
    glColor3f(0.12f, 0.12f, 0.15f);
    glBegin(GL_LINE_LOOP);
    glVertex2f(1.0f, 1.0f);
    glVertex2f(static_cast<float>(w() - 1), 1.0f);
    glVertex2f(static_cast<float>(w() - 1), static_cast<float>(h() - 1));
    glVertex2f(1.0f, static_cast<float>(h() - 1));
    glEnd();
}

Vec2 View::to_screen(const Vec2& pos_m) const {
    const double x = sim_.width_m() > 0.0
        ? pos_m.x / sim_.width_m() * static_cast<double>(w()) : 0.0;
    const double y = sim_.height_m() > 0.0
        ? pos_m.y / sim_.height_m() * static_cast<double>(h()) : 0.0;
    return {x, y};
}

void View::draw_charge_heatmap() {
    const PoissonGrid& grid = sim_.grid;
    if (grid.rho_c_m3.empty()) return;

    const double max_abs = std::max(
        std::abs(sim_.diagnostics.charge_density_min_c_m3),
        std::abs(sim_.diagnostics.charge_density_max_c_m3));
    if (max_abs <= 0.0) return;

    glBegin(GL_QUADS);
    for (int iy = 0; iy < grid.rows - 1; ++iy) {
        for (int ix = 0; ix < grid.cols - 1; ++ix) {
            const double rho = grid.rho_c_m3[grid.index(ix, iy)];
            const double t = clamp_value(std::abs(rho) / max_abs, 0.0, 1.0);
            if (rho >= 0.0) {
                glColor4f(1.0f, 0.34f, 0.18f, static_cast<float>(0.10 + 0.38 * t));
            } else {
                glColor4f(0.18f, 0.64f, 1.0f, static_cast<float>(0.10 + 0.38 * t));
            }
            const double x0 = static_cast<double>(ix) / static_cast<double>(grid.cols - 1) * w();
            const double x1 = static_cast<double>(ix + 1) / static_cast<double>(grid.cols - 1) * w();
            const double y0 = static_cast<double>(iy) / static_cast<double>(grid.rows - 1) * h();
            const double y1 = static_cast<double>(iy + 1) / static_cast<double>(grid.rows - 1) * h();
            glVertex2f(static_cast<float>(x0), static_cast<float>(y0));
            glVertex2f(static_cast<float>(x1), static_cast<float>(y0));
            glVertex2f(static_cast<float>(x1), static_cast<float>(y1));
            glVertex2f(static_cast<float>(x0), static_cast<float>(y1));
        }
    }
    glEnd();
}

void View::draw_field_overlay() {
    const PoissonGrid& grid = sim_.grid;
    if (grid.ex_v_m.empty()) return;

    const int step = std::max(3, grid.cols / 8);
    glColor4f(0.95f, 0.95f, 0.72f, 0.55f);
    glLineWidth(1.0f);
    glBegin(GL_LINES);
    for (int iy = step; iy < grid.rows - 1; iy += step) {
        for (int ix = step; ix < grid.cols - 1; ix += step) {
            const int idx = grid.index(ix, iy);
            const double ex = grid.ex_v_m[idx];
            const double ey = grid.ey_v_m[idx];
            const double mag = std::sqrt(ex * ex + ey * ey);
            if (mag <= 0.0) continue;

            const double x = static_cast<double>(ix) / static_cast<double>(grid.cols - 1) * w();
            const double y = static_cast<double>(iy) / static_cast<double>(grid.rows - 1) * h();
            const double len = clamp_value(std::log10(1.0 + mag) * 2.2, 3.0, 18.0);
            const double ux = ex / mag;
            const double uy = ey / mag;
            glVertex2f(static_cast<float>(x - ux * len * 0.5), static_cast<float>(y - uy * len * 0.5));
            glVertex2f(static_cast<float>(x + ux * len * 0.5), static_cast<float>(y + uy * len * 0.5));
        }
    }
    glEnd();
}

namespace {

std::uint32_t particle_draw_hash(std::size_t index) {
    std::uint32_t x = static_cast<std::uint32_t>(index) * 747796405u + 2891336453u;
    x ^= x >> 16;
    x *= 2246822519u;
    x ^= x >> 13;
    return x;
}

bool particle_passes_draw_fraction(std::size_t index, double fraction) {
    if (fraction >= 1.0) {
        return true;
    }
    if (fraction <= 0.0) {
        return false;
    }
    const std::uint32_t threshold =
        static_cast<std::uint32_t>(clamp_value(fraction, 0.0, 1.0) * 10000.0);
    return (particle_draw_hash(index) % 10000u) < threshold;
}

std::string format_particle_count(std::size_t n) {
    if (n < 1000) {
        return std::to_string(n);
    }
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1)
       << static_cast<double>(n) / 1000.0 << "k";
    return ss.str();
}

}  // namespace

void View::set_particle_color(const Particle& p) const {
    if (p.species == Species::Electron) {
        const double t = clamp_value(p.kinetic_energy_ev / 30.0, 0.0, 1.0);
        glColor3f(
            static_cast<float>(0.32 + 0.35 * t),
            static_cast<float>(0.78 + 0.18 * t),
            1.0f);
    } else if (p.species == Species::NeutralKr) {
        glColor3f(0.56f, 0.72f, 0.62f);
    } else {
        const double q = clamp_value(static_cast<double>(charge_state_for_species(p.species)), 1.0, 5.0);
        glColor3f(1.0f, static_cast<float>(0.72 - 0.09 * q), static_cast<float>(0.26 + 0.10 * q));
    }
}

void View::draw_particles() {
    last_total_particles_ = sim_.particles.size();
    last_drawn_particles_ = 0;

    const double fraction = clamp_value(view_.particle_draw_fraction, 0.0, 1.0);
    glPointSize(5.0f);

    for (int s = 0; s < kSpeciesCount; ++s) {
        if (!view_.species_layer_visible[static_cast<std::size_t>(s)]) {
            continue;
        }
        const auto species = static_cast<Species>(s);
        bool started = false;
        for (std::size_t i = 0; i < sim_.particles.size(); ++i) {
            const Particle& p = sim_.particles[i];
            if (p.species != species) {
                continue;
            }
            if (!particle_passes_draw_fraction(i, fraction)) {
                continue;
            }
            if (!started) {
                glBegin(GL_POINTS);
                started = true;
            }
            const Vec2 screen = to_screen(p.pos_m);
            set_particle_color(p);
            glVertex2f(static_cast<float>(screen.x), static_cast<float>(screen.y));
            ++last_drawn_particles_;
        }
        if (started) {
            glEnd();
        }
    }
}

template <typename Selector>
void View::draw_history_plot(int x, int y, int width, int height,
                              const char* title, Selector selector,
                              double band_low, double band_high, bool log_scale) {
    draw_filled_rect(x, y, width, height, 0.075f, 0.085f, 0.105f, 0.92f);
    draw_rect_outline(x, y, width, height, 0.25f, 0.30f, 0.38f, 0.85f);

    const int left = x + 52;
    const int right = x + width - 14;
    const int top = y + 30;
    const int bottom = y + height - 28;
    const int chart_w = std::max(1, right - left);
    const int chart_h = std::max(1, bottom - top);
    draw_axes(left, top, chart_w, chart_h);

    if (sim_.history.size() < 2) {
        glColor3f(0.92f, 0.94f, 0.97f);
        draw_string(x + 8, y + 18, title);
        return;
    }

    double min_value = std::numeric_limits<double>::max();
    double max_value = -std::numeric_limits<double>::max();
    for (const auto& sample : sim_.history) {
        double value = selector(sample);
        if (log_scale) value = std::log10(std::max(1.0e-30, value));
        min_value = std::min(min_value, value);
        max_value = std::max(max_value, value);
    }

    if (band_low > 0.0 && band_high > band_low && log_scale) {
        min_value = std::min(min_value, std::log10(band_low));
        max_value = std::max(max_value, std::log10(band_high));
    }

    if (min_value == max_value) {
        const double pad = std::abs(min_value) > 0.0 ? std::abs(min_value) * 0.05 : 1.0;
        min_value -= pad;
        max_value += pad;
    }

    const double t0 = sim_.history.front().time_s;
    const double t1 = sim_.history.back().time_s;
    const double time_span = std::max(1.0e-30, t1 - t0);

    auto plot_x = [&](double time_s) {
        return left + ((time_s - t0) / time_span) * chart_w;
    };
    auto plot_y = [&](double value) {
        const double mapped = log_scale ? std::log10(std::max(1.0e-30, value)) : value;
        const double fraction = (mapped - min_value) / (max_value - min_value);
        return bottom - clamp_value(fraction, 0.0, 1.0) * chart_h;
    };

    if (band_low > 0.0 && band_high > band_low) {
        for (double threshold : {1.0e12, 1.0e13, 1.0e14, 1.0e15}) {
            const double yy = plot_y(threshold);
            glColor4f(1.0f, 0.72f, 0.24f, 0.28f);
            glBegin(GL_LINES);
            glVertex2f(static_cast<float>(left), static_cast<float>(yy));
            glVertex2f(static_cast<float>(right), static_cast<float>(yy));
            glEnd();
        }
    }

    glColor3f(0.35f, 0.84f, 1.0f);
    glLineWidth(1.8f);
    glBegin(GL_LINE_STRIP);
    for (const auto& sample : sim_.history) {
        glVertex2f(static_cast<float>(plot_x(sample.time_s)),
                   static_cast<float>(plot_y(selector(sample))));
    }
    glEnd();
    glLineWidth(1.0f);

    std::ostringstream label;
    label << title;
    if (log_scale) label << "   log";
    glColor3f(0.92f, 0.94f, 0.97f);
    draw_string(x + 8, y + 18, label.str().c_str());

    std::ostringstream low_label;
    std::ostringstream high_label;
    low_label << std::setprecision(3) << (log_scale ? std::pow(10.0, min_value) : min_value);
    high_label << std::setprecision(3) << (log_scale ? std::pow(10.0, max_value) : max_value);
    glColor3f(0.72f, 0.77f, 0.84f);
    draw_string(left, y + height - 8, low_label.str().c_str());
    draw_string(std::max(left, right - 86), y + height - 8, high_label.str().c_str());
}

void View::draw_species_population_plot(int x, int y, int width, int height) {
    draw_filled_rect(x, y, width, height, 0.075f, 0.085f, 0.105f, 0.92f);
    draw_rect_outline(x, y, width, height, 0.25f, 0.30f, 0.38f, 0.85f);

    const int left = x + 56;
    const int right = x + width - 14;
    const int top = y + 30;
    const int bottom = y + height - 28;
    const int chart_w = std::max(1, right - left);
    const int chart_h = std::max(1, bottom - top);
    draw_axes(left, top, chart_w, chart_h);

    if (sim_.history.size() < 2) {
        glColor3f(0.92f, 0.94f, 0.97f);
        draw_string(x + 8, y + 18, "Species populations (need >=2 history samples)");
        return;
    }

    // Find global max across tracked species to set the y-axis.
    double max_value = 1.0;
    for (const auto& s : sim_.history) {
        for (double w : s.species_weighted) max_value = std::max(max_value, w);
    }
    const double max_log = std::log10(std::max(1.0, max_value));

    const double t0 = sim_.history.front().time_s;
    const double t1 = sim_.history.back().time_s;
    const double time_span = std::max(1.0e-30, t1 - t0);

    auto plot_x = [&](double t_s) {
        return left + ((t_s - t0) / time_span) * chart_w;
    };
    auto plot_y = [&](double value) {
        const double lv = std::log10(std::max(1.0, value));
        const double frac = lv / std::max(0.5, max_log);
        return bottom - clamp_value(frac, 0.0, 1.0) * chart_h;
    };

    auto draw_series = [&](int sidx, float r, float g, float b) {
        bool any_nonzero = false;
        for (const auto& s : sim_.history) {
            if (s.species_weighted[sidx] > 0.0) { any_nonzero = true; break; }
        }
        if (!any_nonzero) return;
        glColor3f(r, g, b);
        glLineWidth(1.8f);
        glBegin(GL_LINE_STRIP);
        for (const auto& s : sim_.history) {
            glVertex2f(static_cast<float>(plot_x(s.time_s)),
                       static_cast<float>(plot_y(s.species_weighted[sidx])));
        }
        glEnd();
    };
    draw_series(static_cast<int>(Species::Electron),  0.40f, 0.85f, 1.00f);
    draw_series(static_cast<int>(Species::NeutralKr), 0.56f, 0.72f, 0.62f);
    draw_series(static_cast<int>(Species::KrIon1),    1.00f, 0.66f, 0.24f);
    draw_series(static_cast<int>(Species::KrIon2),    1.00f, 0.30f, 0.30f);
    draw_series(static_cast<int>(Species::KrIon3),    0.85f, 0.30f, 1.00f);
    draw_series(static_cast<int>(Species::KrIon4),    0.72f, 0.48f, 1.00f);
    draw_series(static_cast<int>(Species::KrIon5),    1.00f, 0.86f, 0.28f);
    glLineWidth(1.0f);

    glColor3f(0.92f, 0.94f, 0.97f);
    std::ostringstream label;
    label << "Species populations (log)  max="
          << std::scientific << std::setprecision(2) << max_value;
    draw_string(x + 8, y + 18, label.str().c_str());

    // Legend
    int lx = x + 8, ly = y + height - 8;
    glColor3f(0.40f, 0.85f, 1.00f); draw_string(lx, ly, "e-");        lx += 26;
    glColor3f(0.56f, 0.72f, 0.62f); draw_string(lx, ly, "Kr");        lx += 30;
    glColor3f(1.00f, 0.66f, 0.24f); draw_string(lx, ly, "Kr+");       lx += 36;
    glColor3f(1.00f, 0.30f, 0.30f); draw_string(lx, ly, "Kr2+");      lx += 44;
    glColor3f(0.85f, 0.30f, 1.00f); draw_string(lx, ly, "Kr3+");      lx += 44;
    glColor3f(0.72f, 0.48f, 1.00f); draw_string(lx, ly, "Kr4+");      lx += 44;
    glColor3f(1.00f, 0.86f, 0.28f); draw_string(lx, ly, "Kr5+");
}

void View::draw_history_plot_charge_panel(int x, int y, int width, int height) {
    draw_filled_rect(x, y, width, height, 0.075f, 0.085f, 0.105f, 0.92f);
    draw_rect_outline(x, y, width, height, 0.25f, 0.30f, 0.38f, 0.85f);

    const PoissonGrid& grid = sim_.grid;
    if (grid.rho_c_m3.empty()) {
        glColor3f(0.92f, 0.94f, 0.97f);
        draw_string(x + 8, y + 18, "Charge and potential");
        return;
    }

    const int left = x + 42;
    const int top = y + 28;
    const int right = x + width - 14;
    const int bottom = y + height - 18;
    const double max_abs = std::max(
        std::abs(sim_.diagnostics.charge_density_min_c_m3),
        std::abs(sim_.diagnostics.charge_density_max_c_m3));

    glBegin(GL_QUADS);
    for (int iy = 0; iy < grid.rows - 1; ++iy) {
        for (int ix = 0; ix < grid.cols - 1; ++ix) {
            const double rho = grid.rho_c_m3[grid.index(ix, iy)];
            const double t = max_abs > 0.0 ? clamp_value(std::abs(rho) / max_abs, 0.0, 1.0) : 0.0;
            if (rho >= 0.0) {
                glColor4f(1.0f, 0.38f, 0.20f, static_cast<float>(0.22 + 0.62 * t));
            } else {
                glColor4f(0.20f, 0.62f, 1.0f, static_cast<float>(0.22 + 0.62 * t));
            }
            const double x0 = left + static_cast<double>(ix) / static_cast<double>(grid.cols - 1) * (right - left);
            const double x1 = left + static_cast<double>(ix + 1) / static_cast<double>(grid.cols - 1) * (right - left);
            const double y0 = top + static_cast<double>(iy) / static_cast<double>(grid.rows - 1) * (bottom - top);
            const double y1 = top + static_cast<double>(iy + 1) / static_cast<double>(grid.rows - 1) * (bottom - top);
            glVertex2f(static_cast<float>(x0), static_cast<float>(y0));
            glVertex2f(static_cast<float>(x1), static_cast<float>(y0));
            glVertex2f(static_cast<float>(x1), static_cast<float>(y1));
            glVertex2f(static_cast<float>(x0), static_cast<float>(y1));
        }
    }
    glEnd();

    glColor3f(0.92f, 0.94f, 0.97f);
    std::ostringstream label;
    label << "Charge density and potential   phi "
          << std::setprecision(3) << sim_.diagnostics.potential_min_v
          << " to " << sim_.diagnostics.potential_max_v << " V";
    draw_string(x + 8, y + 18, label.str().c_str());
}

void View::draw_histogram_plot(int x, int y, int width, int height,
                                const char* title, const DistributionStats& stats,
                                float red, float green, float blue) {
    draw_filled_rect(x, y, width, height, 0.075f, 0.085f, 0.105f, 0.92f);
    draw_rect_outline(x, y, width, height, 0.25f, 0.30f, 0.38f, 0.85f);

    const int left = x + 42;
    const int right = x + width - 10;
    const int top = y + 28;
    const int bottom = y + height - 28;
    const int chart_w = std::max(1, right - left);
    const int chart_h = std::max(1, bottom - top);

    std::size_t max_count = 1;
    for (const auto& bin : stats.bins) {
        max_count = std::max(max_count, bin.count);
    }

    const double max_plot_value = sim_.params.plot_log_scale
        ? std::log1p(static_cast<double>(max_count))
        : static_cast<double>(max_count);

    draw_axes(left, top, chart_w, chart_h);

    if (!stats.bins.empty()) {
        const double bar_w = chart_w / static_cast<double>(stats.bins.size());
        glBegin(GL_QUADS);
        glColor4f(red, green, blue, 0.82f);
        for (std::size_t i = 0; i < stats.bins.size(); ++i) {
            const double raw_count = static_cast<double>(stats.bins[i].count);
            const double value = sim_.params.plot_log_scale ? std::log1p(raw_count) : raw_count;
            const double fraction = max_plot_value > 0.0 ? value / max_plot_value : 0.0;
            const double bar_h = chart_h * clamp_value(fraction, 0.0, 1.0);
            const double bx = left + static_cast<double>(i) * bar_w;
            const double by = bottom - bar_h;
            glVertex2f(static_cast<float>(bx), static_cast<float>(bottom));
            glVertex2f(static_cast<float>(bx + std::max(1.0, bar_w - 1.0)), static_cast<float>(bottom));
            glVertex2f(static_cast<float>(bx + std::max(1.0, bar_w - 1.0)), static_cast<float>(by));
            glVertex2f(static_cast<float>(bx), static_cast<float>(by));
        }
        glEnd();
    }

    std::ostringstream label;
    label << title << "   mean " << std::setprecision(4) << stats.mean
          << "   sd " << stats.stddev;
    if (sim_.params.plot_log_scale) label << "   log counts";
    glColor3f(0.92f, 0.94f, 0.97f);
    draw_string(x + 8, y + 18, label.str().c_str());

    std::ostringstream low_label, high_label;
    low_label << std::setprecision(4) << stats.min;
    high_label << std::setprecision(4) << stats.max;
    glColor3f(0.72f, 0.77f, 0.84f);
    draw_string(left, y + height - 8, low_label.str().c_str());
    draw_string(std::max(left, right - 72), y + height - 8, high_label.str().c_str());
}

void View::draw_plots() {
    const int margin = 18;
    const int panel_h = std::min(270, std::max(170, h() / 3));
    const int panel_w = std::max(280, w() - 2 * margin);
    const int panel_x = margin;
    const int panel_y = std::max(104, h() - panel_h - margin);

    draw_filled_rect(panel_x, panel_y, panel_w, panel_h, 0.025f, 0.03f, 0.04f, 0.86f);
    draw_rect_outline(panel_x, panel_y, panel_w, panel_h, 0.45f, 0.52f, 0.62f, 0.7f);

    if (sim_.params.plot_mode == 1) {
        draw_histogram_plot(panel_x + 16, panel_y + 18, panel_w - 32, panel_h - 34,
            "Electron energy eV", sim_.diagnostics.electron_energy_distribution,
            0.28f, 0.82f, 1.00f);
        return;
    }
    if (sim_.params.plot_mode == 2) {
        draw_history_plot(panel_x + 16, panel_y + 18, panel_w - 32, panel_h - 34,
            "Ion density cm^-3",
            [](const HistorySample& s) { return s.ion_density_cm3; },
            1.0e12, 1.0e15, true);
        return;
    }
    if (sim_.params.plot_mode == 3) {
        draw_history_plot(panel_x + 16, panel_y + 18, panel_w - 32, panel_h - 34,
            "Ionization rate cm^-3 s^-1",
            [](const HistorySample& s) { return s.ionization_rate_cm3_s; },
            0.0, 0.0, true);
        return;
    }
    if (sim_.params.plot_mode == 4) {
        draw_history_plot_charge_panel(panel_x + 16, panel_y + 18, panel_w - 32, panel_h - 34);
        return;
    }
    if (sim_.params.plot_mode == 5) {
        draw_history_plot(panel_x + 16, panel_y + 18, panel_w - 32, panel_h - 34,
            "Absorbed microwave power W m^-3",
            [](const HistorySample& s) { return s.absorbed_power_density_w_m3; },
            0.0, 0.0, false);
        return;
    }
    if (sim_.params.plot_mode == 6) {
        draw_species_population_plot(panel_x + 16, panel_y + 18, panel_w - 32, panel_h - 34);
        return;
    }

    const int gap = 12;
    const int chart_w = (panel_w - 32 - 2 * gap) / 3;
    const int chart_h = panel_h - 36;
    const int chart_y = panel_y + 18;
    int chart_x = panel_x + 16;

    draw_histogram_plot(chart_x, chart_y, chart_w, chart_h, "e energy eV",
        sim_.diagnostics.electron_energy_distribution, 0.28f, 0.82f, 1.00f);
    chart_x += chart_w + gap;
    draw_history_plot(chart_x, chart_y, chart_w, chart_h, "Ion dens",
        [](const HistorySample& s) { return s.ion_density_cm3; }, 1.0e12, 1.0e15, true);
    chart_x += chart_w + gap;
    draw_history_plot(chart_x, chart_y, chart_w, chart_h, "Ion rate",
        [](const HistorySample& s) { return s.ionization_rate_cm3_s; }, 0.0, 0.0, true);
}

void View::draw_axes(int x, int y, int width, int height) {
    glColor4f(0.55f, 0.61f, 0.70f, 0.8f);
    glBegin(GL_LINES);
    glVertex2f(static_cast<float>(x), static_cast<float>(y));
    glVertex2f(static_cast<float>(x), static_cast<float>(y + height));
    glVertex2f(static_cast<float>(x), static_cast<float>(y + height));
    glVertex2f(static_cast<float>(x + width), static_cast<float>(y + height));
    glEnd();
}

void View::draw_filled_rect(int x, int y, int width, int height,
                             float red, float green, float blue, float alpha) {
    glColor4f(red, green, blue, alpha);
    glBegin(GL_QUADS);
    glVertex2f(static_cast<float>(x), static_cast<float>(y));
    glVertex2f(static_cast<float>(x + width), static_cast<float>(y));
    glVertex2f(static_cast<float>(x + width), static_cast<float>(y + height));
    glVertex2f(static_cast<float>(x), static_cast<float>(y + height));
    glEnd();
}

void View::draw_rect_outline(int x, int y, int width, int height,
                              float red, float green, float blue, float alpha) {
    glColor4f(red, green, blue, alpha);
    glBegin(GL_LINE_LOOP);
    glVertex2f(static_cast<float>(x), static_cast<float>(y));
    glVertex2f(static_cast<float>(x + width), static_cast<float>(y));
    glVertex2f(static_cast<float>(x + width), static_cast<float>(y + height));
    glVertex2f(static_cast<float>(x), static_cast<float>(y + height));
    glEnd();
}

void View::draw_text_overlay() {
    std::ostringstream ss;
    ss << std::scientific << std::setprecision(3)
       << "Krypton plasma PIC-MCC   Superparticles: " << sim_.particles.size()
       << "   t: " << sim_.time << " s"
       << "   dt: " << sim_.plasma_params.dt_s << " s"
       << "\nNeutral Kr: " << sim_.diagnostics.neutral_density_m3 * 1.0e-6
       << " cm^-3  N_Kr=" << std::scientific << std::setprecision(6)
       << sim_.diagnostics.neutral_count
       << " (d=" << std::showpos << std::setprecision(3)
       << (sim_.diagnostics.neutral_count - sim_.n_kr_neutral_initial) << std::noshowpos
       << ", Kr->Kr+ w=" << sim_.diagnostics.cumulative_ionized_weight_by_channel[0] << ")"
       << std::setprecision(3)
       << "  P: " << sim_.plasma_params.pressure_pa
       << " Pa   Tg: " << sim_.plasma_params.gas_temperature_k << " K";

    if (!species_panel_open_) {
        ss << "\nN_e=" << sim_.diagnostics.species[Species::Electron];
        ss << "  N_Kr=" << sim_.diagnostics.species[Species::NeutralKr];
        if (sim_.diagnostics.species[Species::KrIon1] > 0.0)
            ss << "  N_Kr+="   << sim_.diagnostics.species[Species::KrIon1];
        if (sim_.diagnostics.species[Species::KrIon2] > 0.0)
            ss << "  N_Kr2+="  << sim_.diagnostics.species[Species::KrIon2];
        if (sim_.diagnostics.species[Species::KrIon3] > 0.0)
            ss << "  N_Kr3+=" << sim_.diagnostics.species[Species::KrIon3];
        if (sim_.diagnostics.species[Species::KrIon4] > 0.0)
            ss << "  N_Kr4+=" << sim_.diagnostics.species[Species::KrIon4];
        if (sim_.diagnostics.species[Species::KrIon5] > 0.0)
            ss << "  N_Kr5+=" << sim_.diagnostics.species[Species::KrIon5];
    } else {
        ss << "\nSpecies counts: see Species inventory window";
    }

    const bool draw_subset = last_drawn_particles_ < last_total_particles_ ||
        view_.particle_draw_fraction < 1.0;
    bool any_layer_hidden = false;
    for (bool visible : view_.species_layer_visible) {
        if (!visible) {
            any_layer_hidden = true;
            break;
        }
    }
    if (draw_subset || any_layer_hidden) {
        ss << "\nViewport draw: " << format_particle_count(last_drawn_particles_)
           << " / " << format_particle_count(last_total_particles_);
        if (last_total_particles_ > 0 && last_drawn_particles_ < last_total_particles_) {
            const double pct = 100.0 * static_cast<double>(last_drawn_particles_) /
                static_cast<double>(last_total_particles_);
            ss << " (" << std::fixed << std::setprecision(1) << pct << "%)";
            ss << std::scientific << std::setprecision(3);
        }
    }

    ss << "  ionizations(cum)=" << sim_.diagnostics.cumulative_ionization_events_by_channel[0]
       << "/" << sim_.diagnostics.cumulative_ionization_events_by_channel[1]
       << "/" << sim_.diagnostics.cumulative_ionization_events_by_channel[2]
       << "/" << sim_.diagnostics.cumulative_ionization_events_by_channel[3]
       << "/" << sim_.diagnostics.cumulative_ionization_events_by_channel[4]
       << "  charge_bal_err=" << std::fixed << std::setprecision(1)
       << sim_.diagnostics.charge_balance_error()
       << std::scientific << std::setprecision(3);

    ss << "\nIon density: " << sim_.diagnostics.ion_density_cm3
       << " cm^-3   Electron temp: " << sim_.diagnostics.electron_temperature_ev
       << " eV   Ionization rate: " << sim_.diagnostics.ionization_rate_cm3_s
       << " cm^-3 s^-1"
       << "\nMicrowave: " << (sim_.params.field_enabled ? "on" : "off")
       << "   E0: " << sim_.plasma_params.microwave_e0_v_m
       << " V/m   freq: " << sim_.plasma_params.microwave_frequency_hz
       << " Hz   pol: " << polarization_name(sim_.params.polarization)
       << "\nBoundary: " << boundary_mode_name(sim_.params.boundary_mode)
       << "   Stop: " << ion_density_stop_name(sim_.params.ion_density_stop_mode)
       << "   Plot: " << (sim_.params.show_plots ? plot_mode_name(sim_.params.plot_mode) : "off")
       << "\nPoisson phi: " << sim_.diagnostics.potential_min_v
       << " to " << sim_.diagnostics.potential_max_v
       << " V   charge: " << sim_.diagnostics.charge_density_min_c_m3
       << " to " << sim_.diagnostics.charge_density_max_c_m3
       << " C/m^3   FPS: " << std::fixed << std::setprecision(1) << sim_.diagnostics.fps;

    glColor3f(0.9f, 0.9f, 0.9f);
    std::string text = ss.str();
    int line = 0;
    std::string current;
    for (char ch : text) {
        if (ch == '\n') {
            draw_string(12, 22 + line * 18, current.c_str());
            current.clear();
            line++;
        } else {
            current.push_back(ch);
        }
    }
    if (!current.empty()) {
        draw_string(12, 22 + line * 18, current.c_str());
    }
}

void View::draw_string(int x, int y, const char* s) {
    gl_font(FL_COURIER, 13);
    gl_draw(s, x, y);
}

}  // namespace demoexcimer
