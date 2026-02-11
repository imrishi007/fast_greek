/**
 * @file main.cpp
 * @brief Benchmark and validation harness for the FastGreeks C++ library.
 *
 * Runs correctness checks against known BSM values, then benchmarks raw
 * throughput for pricing and Greeks computation. Compare output against
 * the legacy Python/Numba implementation to quantify the speedup.
 *
 * Build:
 *   cmake -B build -DCMAKE_BUILD_TYPE=Release
 *   cmake --build build --config Release
 *   ./build/benchmark          (Linux/macOS)
 *   .\build\Release\benchmark  (Windows)
 */

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>

#include "fast_greeks.hpp"

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

/**
 * @brief Prevent the compiler from optimizing away a computed value.
 *
 * Uses an inline-asm fence (GCC/Clang) or a volatile read (MSVC) to ensure
 * the value is materialized and not dead-code-eliminated.
 */
template <typename T>
inline void do_not_optimize(T const& value) {
#if defined(__GNUC__) || defined(__clang__)
  asm volatile("" : : "r,m"(value) : "memory");
#else
  volatile T sink = value;
  (void)sink;
#endif
}

static void print_separator() { std::cout << std::string(72, '-') << "\n"; }

// ---------------------------------------------------------------------------
// Correctness validation
// ---------------------------------------------------------------------------

static bool validate() {
  std::cout << "PHASE 1: Correctness Validation\n";
  print_separator();

  // Standard test parameters: S=100, K=100, T=1, r=5%, sigma=20%, q=0%
  constexpr double S = 100.0;
  constexpr double K = 100.0;
  constexpr double T = 1.0;
  constexpr double r = 0.05;
  constexpr double sigma = 0.20;
  constexpr double q = 0.0;

  // Known reference values (Black-Scholes analytical, verified independently)
  // Call price ~ 10.4506, Put price ~ 5.5735
  constexpr double ref_call_price = 10.4506;
  constexpr double ref_put_price = 5.5735;
  constexpr double tol = 0.01;  // Tolerance for reference comparison

  bool passed = true;
  auto check = [&](const char* name, double computed, double expected,
                   double eps) {
    const bool ok = std::abs(computed - expected) < eps;
    std::printf("  %-22s = %12.6f  (ref: %12.6f)  [%s]\n", name, computed,
                expected, ok ? "PASS" : "FAIL");
    if (!ok) passed = false;
  };

  // -- Free-standing API --
  const double cp = fast_greeks::bsm::price_call(S, K, T, r, sigma, q);
  const double pp = fast_greeks::bsm::price_put(S, K, T, r, sigma, q);

  check("Call Price", cp, ref_call_price, tol);
  check("Put Price", pp, ref_put_price, tol);

  // Put-Call Parity: C - P = S*exp(-qT) - K*exp(-rT)
  const double parity_lhs = cp - pp;
  const double parity_rhs = S * std::exp(-q * T) - K * std::exp(-r * T);
  check("Put-Call Parity", parity_lhs, parity_rhs, 1e-8);

  // Greeks
  const double dc = fast_greeks::bsm::delta_call(S, K, T, r, sigma, q);
  const double dp = fast_greeks::bsm::delta_put(S, K, T, r, sigma, q);
  const double g = fast_greeks::bsm::gamma(S, K, T, r, sigma, q);
  const double v = fast_greeks::bsm::vega(S, K, T, r, sigma, q);
  const double tc = fast_greeks::bsm::theta_call(S, K, T, r, sigma, q);
  const double tp = fast_greeks::bsm::theta_put(S, K, T, r, sigma, q);
  const double rc = fast_greeks::bsm::rho_call(S, K, T, r, sigma, q);
  const double rp = fast_greeks::bsm::rho_put(S, K, T, r, sigma, q);

  // Delta call - delta put = exp(-qT) (relationship for q=0 simplifies to 1.0)
  check("Delta_C - Delta_P", dc - dp, std::exp(-q * T), 1e-8);

  std::printf("  %-22s = %12.6f\n", "Call Delta", dc);
  std::printf("  %-22s = %12.6f\n", "Put Delta", dp);
  std::printf("  %-22s = %12.6f\n", "Gamma", g);
  std::printf("  %-22s = %12.6f\n", "Vega", v);
  std::printf("  %-22s = %12.6f\n", "Call Theta", tc);
  std::printf("  %-22s = %12.6f\n", "Put Theta", tp);
  std::printf("  %-22s = %12.6f\n", "Call Rho", rc);
  std::printf("  %-22s = %12.6f\n", "Put Rho", rp);

  // -- Polymorphic API --
  std::cout << "\n  Polymorphic API:\n";
  fast_greeks::CallOption call(S, K, T, r, sigma, q);
  fast_greeks::PutOption put(S, K, T, r, sigma, q);

  check("CallOption.price()", call.price(), cp, 1e-12);
  check("PutOption.price()", put.price(), pp, 1e-12);
  check("CallOption.delta()", call.delta(), dc, 1e-12);
  check("PutOption.delta()", put.delta(), dp, 1e-12);
  check("CallOption.gamma()", call.gamma(), g, 1e-12);
  check("PutOption.gamma()", put.gamma(), g, 1e-12);

  // -- IV Solver --
  std::cout << "\n  Implied Volatility Solver:\n";
  const double iv_call = fast_greeks::IVSolver::call(cp, S, K, T, r, q);
  const double iv_put = fast_greeks::IVSolver::put(pp, S, K, T, r, q);
  check("IV (call)", iv_call, sigma, 1e-8);
  check("IV (put)", iv_put, sigma, 1e-8);

  // -- Edge Cases --
  std::cout << "\n  Edge Cases:\n";
  const double expired_call =
      fast_greeks::bsm::price_call(105.0, 100.0, 0.0, r, sigma);
  const double expired_put =
      fast_greeks::bsm::price_put(95.0, 100.0, 0.0, r, sigma);
  check("Expired ITM Call", expired_call, 5.0, 1e-12);
  check("Expired ITM Put", expired_put, 5.0, 1e-12);

  const double zero_vol_call = fast_greeks::bsm::price_call(S, K, T, r, 0.0);
  const double zero_vol_ref =
      std::exp(-r * T) * std::max(S * std::exp(r * T) - K, 0.0);
  check("Zero-vol call", zero_vol_call, zero_vol_ref, 1e-10);

  print_separator();
  std::cout << (passed ? "All validation checks PASSED.\n"
                       : "Some checks FAILED.\n");
  std::cout << "\n";
  return passed;
}

// ---------------------------------------------------------------------------
// Benchmark
// ---------------------------------------------------------------------------

/**
 * @brief Run a tight-loop benchmark and return elapsed nanoseconds per
 * iteration.
 *
 * @tparam Func Callable taking no arguments, returning double.
 * @param label Name of the benchmark.
 * @param f     The function to benchmark.
 * @param n     Number of iterations.
 * @return Nanoseconds per call.
 */
template <typename Func>
static double bench(const char* label, Func f, std::uint64_t n) {
  auto start = std::chrono::high_resolution_clock::now();
  for (std::uint64_t i = 0; i < n; ++i) {
    do_not_optimize(f());
  }
  auto end = std::chrono::high_resolution_clock::now();
  const double ns =
      std::chrono::duration<double, std::nano>(end - start).count();
  const double ns_per_call = ns / static_cast<double>(n);
  std::printf("  %-28s  %10.1f ns/call  (%llu iters)\n", label, ns_per_call,
              static_cast<unsigned long long>(n));
  return ns_per_call;
}

static void run_benchmarks() {
  std::cout << "PHASE 2: Performance Benchmarks\n";
  print_separator();

  constexpr double S = 100.0, K = 100.0, T = 0.25, r = 0.05, sigma = 0.20,
                   q = 0.02;
  constexpr std::uint64_t N = 10'000'000;

  std::cout << "  Parameters: S=100  K=100  T=0.25  r=5%  sigma=20%  q=2%\n";
  std::printf("  Iterations: %llu\n\n", static_cast<unsigned long long>(N));

  // Free-standing functions (zero virtual dispatch overhead)
  std::cout << "  [Free-standing API]\n";
  bench(
      "price_call",
      [&] { return fast_greeks::bsm::price_call(S, K, T, r, sigma, q); }, N);
  bench(
      "price_put",
      [&] { return fast_greeks::bsm::price_put(S, K, T, r, sigma, q); }, N);
  bench(
      "delta_call",
      [&] { return fast_greeks::bsm::delta_call(S, K, T, r, sigma, q); }, N);
  bench(
      "delta_put",
      [&] { return fast_greeks::bsm::delta_put(S, K, T, r, sigma, q); }, N);
  bench(
      "gamma", [&] { return fast_greeks::bsm::gamma(S, K, T, r, sigma, q); },
      N);
  bench(
      "vega", [&] { return fast_greeks::bsm::vega(S, K, T, r, sigma, q); }, N);
  bench(
      "theta_call",
      [&] { return fast_greeks::bsm::theta_call(S, K, T, r, sigma, q); }, N);
  bench(
      "theta_put",
      [&] { return fast_greeks::bsm::theta_put(S, K, T, r, sigma, q); }, N);
  bench(
      "rho_call",
      [&] { return fast_greeks::bsm::rho_call(S, K, T, r, sigma, q); }, N);
  bench(
      "rho_put",
      [&] { return fast_greeks::bsm::rho_put(S, K, T, r, sigma, q); }, N);
  std::cout << "\n";

  // Polymorphic dispatch
  std::cout << "  [Polymorphic API]\n";
  fast_greeks::CallOption call(S, K, T, r, sigma, q);
  fast_greeks::PutOption put(S, K, T, r, sigma, q);
  fast_greeks::Option* opt_call = &call;
  fast_greeks::Option* opt_put = &put;

  bench("CallOption::price()", [&] { return opt_call->price(); }, N);
  bench("PutOption::price()", [&] { return opt_put->price(); }, N);
  bench("CallOption::delta()", [&] { return opt_call->delta(); }, N);
  bench("CallOption::gamma()", [&] { return opt_call->gamma(); }, N);
  bench("CallOption::vega()", [&] { return opt_call->vega(); }, N);
  std::cout << "\n";

  // IV Solver
  std::cout << "  [IV Solver]\n";
  const double market_call = fast_greeks::bsm::price_call(S, K, T, r, sigma, q);
  const double market_put = fast_greeks::bsm::price_put(S, K, T, r, sigma, q);
  constexpr std::uint64_t N_IV = 1'000'000;

  bench(
      "IVSolver::call()",
      [&] { return fast_greeks::IVSolver::call(market_call, S, K, T, r, q); },
      N_IV);
  bench(
      "IVSolver::put()",
      [&] { return fast_greeks::IVSolver::put(market_put, S, K, T, r, q); },
      N_IV);

  print_separator();

  // Summary
  std::cout << "\n  Throughput summary (free-standing price_call at " << N
            << " iters):\n";
  const auto t0 = std::chrono::high_resolution_clock::now();
  for (std::uint64_t i = 0; i < N; ++i) {
    do_not_optimize(fast_greeks::bsm::price_call(S, K, T, r, sigma, q));
  }
  const auto t1 = std::chrono::high_resolution_clock::now();
  const double total_s = std::chrono::duration<double>(t1 - t0).count();
  const double calls_per_sec = static_cast<double>(N) / total_s;
  std::printf("    %.2f million price_call/sec\n", calls_per_sec / 1.0e6);
  std::printf("    Total time for %llu calls: %.3f s\n\n",
              static_cast<unsigned long long>(N), total_s);
}

// ---------------------------------------------------------------------------
// Entry point
// ---------------------------------------------------------------------------

int main() {
  std::cout << "\n";
  std::cout << "==============================================================="
               "=========\n";
  std::cout << "  FastGreeks v2.0.0 -- C++20 Black-Scholes-Merton Engine\n";
  std::cout << "==============================================================="
               "=========\n\n";

  const bool ok = validate();
  run_benchmarks();

  std::cout << "==============================================================="
               "=========\n";
  std::cout
      << "  Benchmark complete. Legacy Python/Numba code is now deprecated.\n";
  std::cout << "==============================================================="
               "=========\n\n";

  return ok ? 0 : 1;
}
