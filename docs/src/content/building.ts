import type { Section } from "./index";
import { code, callout, details, srcRef, ic, table } from "../render";

export const building: Section = {
  id: "building",
  title: "Building & Running",
  group: "Operations",
  lead: "CMake, dependencies, and the command-line interface.",
  render: () => `
    <h2>Dependencies</h2>

    ${table(
      ["Library", "Used for", "Notes"],
      [
        ["HDF5 (C)", "Time-shot export", "<code>find_package(HDF5 REQUIRED COMPONENTS C)</code>"],
        ["FLTK", "GUI window/widgets", "macOS: <code>brew install fltk</code>. <code>find_package(FLTK)</code> with manual fallback"],
        ["OpenGL", "Canvas rendering", "Comes with the system on macOS/Linux"],
        ["Metal / Foundation / QuartzCore", "GPU backend on Apple", "Linked automatically when <code>APPLE</code> is set"],
        ["Cocoa", "App menu glue (macOS)", "Linked into the <code>demoexcimer</code> executable target only"],
      ],
    )}

    <p>Compiler: C++17. No exotic features (no concepts, no <code>std::format</code>).
    On macOS the build adds Objective-C++ for the Metal driver.</p>

    <h2>Build</h2>

    ${code(`# from the repo root
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# run the UI
./build/demoexcimer

# headless benchmark
./build/demoexcimer --bench=small --backend=both
./build/demoexcimer --bench=medium --backend=cpu
./build/demoexcimer --bench=large  --backend=metal

# smoke tests
./build/demoexcimer --conservation-smoke=500
./build/demoexcimer --conservation-smoke=500 --backend=metal
./build/demoexcimer --metal-periodic-parity
./build/demoexcimer --threshold-smoke
./build/demoexcimer --bounded-growth-smoke=250
./build/demoexcimer --neutral-locality-smoke=400
./build/demoexcimer --preset=discharge_krf --conservation-smoke=100

# RAII gate
cmake --build build --target check-raii`, "bash")}

    ${callout("CMake source list is authoritative",
      `<p>If you add or rename a C++ file under <code>src/</code>, add it to
      the ${ic("excimer_core")} or ${ic("demoexcimer")} source list in
      ${srcRef("CMakeLists.txt")}. Metal kernel files are picked up
      automatically by the <code>foreach(_src ${"$"}{METAL_KERNEL_FILES})</code>
      loop — but you still need to add new <code>.metal</code> files to that
      list.</p>`,
      "warn")}

    <h2>Build types</h2>

    ${table(
      ["Type", "Flags"],
      [
        ["Release (default)", "<code>-O3</code> typical"],
        ["RelWithDebInfo",    "Optimized + symbols, recommended for profiling"],
        ["Debug",             "<code>-O0 -g</code>"],
        ["Asan (manual)",     "Out-of-tree configure: <code>cmake -B build-asan -DCMAKE_CXX_FLAGS=\\\"-fsanitize=address -g\\\"</code>"],
      ],
    )}

    <p>The repo includes <code>build/</code> and <code>build-asan/</code> as
    sibling out-of-source directories — pick whichever to point your IDE at.</p>

    <h2>Bench presets</h2>

    <p>Defined in ${srcRef("include/demoexcimer/bench/bench_cases.h")}:</p>

    ${code(`{"small",    10'000,  33,  33, 1000, 2.0e-13, 1.0, 101325.0, 2.5e6},
{"medium",  100'000,  65,  65, 1000, 2.0e-13, 1.0, 101325.0, 2.5e6},
{"large", 1'000'000, 129, 129,  500, 2.0e-13, 1.0, 101325.0, 2.5e6},`, "cpp")}

    <p>The presets fix particle count, grid size, step count, time step,
    domain size, pressure, and microwave amplitude — i.e. everything that
    affects the runtime of the inner loop. The output is a CSV + HTML pair
    timestamped to the working directory.</p>

    ${details("CLI argument summary",
      `${code(`./demoexcimer                                  # interactive UI
./demoexcimer --bench[=small|medium|large|all] [--backend=cpu|metal|both]
./demoexcimer --conservation-smoke[=N_STEPS]   # default 500
./demoexcimer --conservation-smoke=500 --backend=metal
./demoexcimer --metal-periodic-parity          # CPU vs Metal periodic PIC
./demoexcimer --threshold-smoke                # ~ instant
./demoexcimer --bounded-growth-smoke[=N_STEPS] # default 250
./demoexcimer --help`, "bash")}`)}
  `,
};
