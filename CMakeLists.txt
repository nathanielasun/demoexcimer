cmake_minimum_required(VERSION 3.16)
if(APPLE)
    project(demoexcimer LANGUAGES CXX OBJCXX)
else()
    project(demoexcimer LANGUAGES CXX)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(APPLE)
    set(CMAKE_OSX_ARCHITECTURES "${CMAKE_HOST_SYSTEM_PROCESSOR}" CACHE STRING "Build architectures")
endif()

# ---------------------------------------------------------------------------
# Library: excimer_core (no UI dependencies — physics + IO)
# ---------------------------------------------------------------------------

add_library(excimer_core STATIC
    src/core/math.cpp
    src/core/species.cpp
    src/core/drive_presets.cpp
    src/mcc/cross_section.cpp
    src/diag/diagnostics.cpp
    src/fields/poisson_grid.cpp
    src/fields/magnetic_grid.cpp
    src/fields/neutral_field.cpp
    src/fields/electric_drive.cpp
    src/fields/field_system.cpp
    src/chemistry/state_network.cpp
    src/pusher/pusher.cpp
    src/ui/labels.cpp
    src/io/html_export.cpp
    src/io/hdf5_export.cpp
    src/backend/cpu/cpu_backend.cpp
    src/backend/backend_factory.cpp
    src/bench/benchmark.cpp
    src/simulation.cpp
)

enable_testing()
add_executable(excimer_tests tests/test_pusher.cpp tests/test_drive.cpp)
target_link_libraries(excimer_tests PRIVATE excimer_core)
add_test(NAME excimer_unit_tests COMMAND excimer_tests)

if(APPLE)
    # Concatenate all .metal sources into a single string and embed it as a
    # C++ raw-string literal via configure_file. The runtime calls
    # [device newLibraryWithSource:] to compile at startup (~10 ms).
    set(METAL_KERNEL_FILES
        ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/kernels/common.metal
        ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/kernels/deposit.metal
        ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/kernels/poisson.metal
        ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/kernels/efield.metal
        ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/kernels/push.metal
        ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/kernels/boundaries.metal
        ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/kernels/mcc.metal
    )
    option(DEMOEXCIMER_METAL_FAST_MATH "Enable fast-math for Metal shader compile" ON)
    set(METAL_KERNEL_COMBINED "")
    foreach(_src ${METAL_KERNEL_FILES})
        file(READ ${_src} _content)
        # Strip duplicate "#include \"common.metal\"" since common is prepended.
        string(REGEX REPLACE "#include \"common\\.metal\"\n" "" _content "${_content}")
        string(APPEND METAL_KERNEL_COMBINED "// === ${_src} ===\n${_content}\n")
    endforeach()

    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/cmake/metal_sources.h.in
        ${CMAKE_CURRENT_BINARY_DIR}/generated/demoexcimer/backend/metal_sources.h
        @ONLY
    )

    target_sources(excimer_core PRIVATE
        src/backend/metal/metal_backend.mm
    )
    target_include_directories(excimer_core PRIVATE
        ${CMAKE_CURRENT_BINARY_DIR}/generated
    )
    set_source_files_properties(
        src/backend/metal/metal_backend.mm
        PROPERTIES COMPILE_FLAGS "-fobjc-arc"
    )
    target_compile_definitions(excimer_core PUBLIC DEMOEXCIMER_HAVE_METAL=1)
    if(DEMOEXCIMER_METAL_FAST_MATH)
        target_compile_definitions(excimer_core PUBLIC DEMOEXCIMER_METAL_FAST_MATH=1)
    else()
        target_compile_definitions(excimer_core PUBLIC DEMOEXCIMER_METAL_FAST_MATH=0)
    endif()
    target_link_libraries(excimer_core PUBLIC
        "-framework Metal"
        "-framework Foundation"
        "-framework QuartzCore"
    )
endif()

target_include_directories(excimer_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

# HDF5
find_package(HDF5 REQUIRED COMPONENTS C)
target_include_directories(excimer_core PUBLIC ${HDF5_INCLUDE_DIRS})
target_link_libraries(excimer_core PUBLIC ${HDF5_C_LIBRARIES})
target_compile_definitions(excimer_core PUBLIC ${HDF5_C_DEFINITIONS})

# ---------------------------------------------------------------------------
# Executable: demopic (FLTK + OpenGL UI on top of excimer_core)
# ---------------------------------------------------------------------------

add_executable(demoexcimer
    src/ui/view.cpp
    src/ui/app.cpp
    src/ui/species_panel.cpp
    src/main.cpp
)

target_link_libraries(demoexcimer PRIVATE excimer_core)

# FLTK provides a CMake config in modern installs; fall back to find_library
# for headers + libs from a homebrew-style layout.
find_package(FLTK QUIET)

if(FLTK_FOUND)
    target_include_directories(demoexcimer PRIVATE ${FLTK_INCLUDE_DIR})
    target_link_libraries(demoexcimer PRIVATE ${FLTK_LIBRARIES})
else()
    find_path(FLTK_INCLUDE_DIR FL/Fl.H
        HINTS ENV FLTK_DIR
        PATH_SUFFIXES include
    )
    find_library(FLTK_LIBRARY NAMES fltk)
    find_library(FLTK_GL_LIBRARY NAMES fltk_gl)
    if(NOT FLTK_INCLUDE_DIR OR NOT FLTK_LIBRARY OR NOT FLTK_GL_LIBRARY)
        message(FATAL_ERROR "FLTK (with GL) not found. Install fltk and rerun cmake.")
    endif()
    target_include_directories(demoexcimer PRIVATE ${FLTK_INCLUDE_DIR})
    target_link_libraries(demoexcimer PRIVATE ${FLTK_GL_LIBRARY} ${FLTK_LIBRARY})
endif()

find_package(OpenGL REQUIRED)
target_link_libraries(demoexcimer PRIVATE OpenGL::GL)

if(APPLE)
    target_link_libraries(demoexcimer PRIVATE "-framework Cocoa")
endif()

# ---------------------------------------------------------------------------
# check-raii: fail if new/delete leaks outside src/ui/ or src/backend/metal/.
# ---------------------------------------------------------------------------

add_custom_target(check-raii
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_no_new_delete.sh
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Verifying no new/delete outside documented FLTK + Metal scopes"
    VERBATIM
)

# Warnings
if(MSVC)
    target_compile_options(excimer_core PRIVATE /W4)
    target_compile_options(demoexcimer PRIVATE /W4)
else()
    target_compile_options(excimer_core PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(demoexcimer PRIVATE -Wall -Wextra -Wpedantic)
endif()
