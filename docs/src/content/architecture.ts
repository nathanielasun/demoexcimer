import type { Section } from "./index";
import { code, details, callout, srcRef, ic, table } from "../render";

export const architecture: Section = {
  id: "architecture",
  title: "Architecture",
  group: "Getting Started",
  lead: "Two CMake targets: a static library excimer_core (physics + IO, headless) and an executable demoexcimer (FLTK/OpenGL UI on top).",
  render: () => `
    <h2>Targets</h2>

    ${table(
      ["Target", "Kind", "Depends on"],
      [
        [ic("excimer_core"), "STATIC library", "HDF5 (C), optionally Metal/Foundation/QuartzCore on macOS"],
        [ic("demoexcimer"), "Executable",      ic("excimer_core") + ", FLTK, OpenGL, Cocoa (macOS)"],
        [ic("check-raii"), "Custom target", "Runs " + srcRef("tools/check_no_new_delete.sh")],
      ],
    )}

    <p>${ic("excimer_core")} is fully headless — the entire physics, IO, and benchmark
    layer can be linked into other harnesses without dragging in FLTK. The
    executable target only adds <code>src/ui/</code> and <code>src/main.cpp</code>.</p>

    <h2>Directory layout</h2>

    ${code(`include/demoexcimer/
  backend/        backend.h, cpu_backend.h, metal_backend.h
  bench/          bench_cases.h, benchmark.h
  core/           constants.h, math.h, params.h, particle.h, species.h
  diag/           diagnostics.h
  fields/         poisson_grid.h
  mcc/            cross_section.h
  pusher/         pusher.h
  ui/             app.h, labels.h, view.h
  simulation.h    top-level orchestration class

src/
  backend/
    backend_factory.cpp        ← picks CPU or Metal
    cpu/cpu_backend.cpp        ← reference per-step ops
    metal/metal_backend.mm     ← Metal driver (Obj-C++, ARC)
    metal/kernels/*.metal      ← GPU shaders (concatenated and embedded at build)
  bench/benchmark.cpp
  core/math.cpp, species.cpp
  diag/diagnostics.cpp
  fields/poisson_grid.cpp
  io/hdf5_export.cpp, html_export.cpp
  mcc/cross_section.cpp
  pusher/pusher.cpp
  ui/app.cpp, view.cpp, labels.cpp
  simulation.cpp
  main.cpp

cmake/metal_sources.h.in       ← template: kernels are concatenated, embedded
tools/check_no_new_delete.sh   ← RAII gate (see callout below)`, "text")}

    <h2>Backend abstraction</h2>

    <p>The ${ic("Backend")} interface lives in
    ${srcRef("include/demoexcimer/backend/backend.h")}.
    Every per-step operation goes through a virtual call so the same simulation
    state can be advanced by either implementation:</p>

    ${code(`class Backend {
public:
    virtual ~Backend() = default;
    virtual const char* name() const = 0;

    virtual void bind(std::vector<Particle>&, PoissonGrid&) = 0;
    virtual void sync_to_device()   = 0;   // host -> device (no-op on CPU)
    virtual void sync_from_device() = 0;   // device -> host (no-op on CPU)

    virtual void   deposit_charge_cic() = 0;
    virtual double solve_poisson(bool periodic, int iterations, double omega) = 0;
    virtual void   compute_e_field(bool periodic) = 0;
    virtual double gather_and_push(double t_s, const Vec3& B_uniform,
                                   const MicrowaveParams& mw, double dt_s) = 0;
    virtual double reduce_kinetic_energy_ev() = 0;
};`, "cpp")}

    <p>The factory ${ic("make_backend(BackendKind)")} returns a CpuBackend
    unconditionally, and a MetalBackend when the build defined
    ${ic("DEMOEXCIMER_HAVE_METAL=1")} (Apple platforms only). Hot-swap between
    backends is safe between steps because host state is authoritative:
    a switch syncs back from the device, constructs a fresh backend, binds it,
    and uploads.</p>

    ${callout("RAII policy",
      `<p>The script ${srcRef("tools/check_no_new_delete.sh")} fails the build
      if a bare <code>new</code> or <code>delete</code> appears outside
      <code>src/ui/</code> (FLTK widget construction) or
      <code>src/backend/metal/</code> (Obj-C++ method selectors like
      <code>[device newCommandQueue]</code>). The rest of the code uses
      <code>std::vector</code>, <code>std::unique_ptr</code>, and stack
      allocation. Run with <code>cmake --build build --target check-raii</code>.</p>`,
      "warn")}

    ${details("Why excimer_core is a static lib, not a header-only template",
      `<p>Single point of compile for HDF5 + Metal driver code, and a small
      enough surface (~3,000 lines of .cpp + .mm) that .cpp inclusion is
      cheaper than templates. Also makes the benchmark + smoke-test binary
      identical to the UI binary's physics, which is important for the
      conservation tests in ${srcRef("src/main.cpp")} to mean anything.</p>`)}
  `,
};
