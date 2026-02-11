cmake_minimum_required(VERSION 3.20)
project(FastGreeks
    VERSION     2.0.0
    LANGUAGES   CXX
    DESCRIPTION "High-performance header-only Black-Scholes-Merton Greeks library"
)

# ── C++20 Standard ──────────────────────────────────────────────────────────
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ── Header-only library target ──────────────────────────────────────────────
add_library(fast_greeks INTERFACE)
target_include_directories(fast_greeks INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# ── Benchmark executable ────────────────────────────────────────────────────
add_executable(benchmark src/main.cpp)
target_link_libraries(benchmark PRIVATE fast_greeks)

# ── Compiler-specific optimizations ─────────────────────────────────────────
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(benchmark PRIVATE
        -O3                 # Aggressive optimization
        -march=native       # Target host CPU instruction set
        -ffast-math         # Floating-point optimizations (matches Numba fastmath=True)
        -funroll-loops      # Unroll loops for throughput
        -flto               # Link-time optimization
    )
    target_link_options(benchmark PRIVATE -flto)
elseif(MSVC)
    target_compile_options(benchmark PRIVATE
        /O2                 # Maximum optimization
        /fp:fast            # Fast floating point
        /GL                 # Whole program optimization
        /arch:AVX2          # AVX2 instruction set
    )
    target_link_options(benchmark PRIVATE /LTCG)
endif()
