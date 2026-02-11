/**
 * @file fast_greeks.hpp
 * @brief High-performance, header-only Black-Scholes-Merton option pricing and
 * Greeks library.
 *
 * Provides compile-time and runtime computation of European option prices and
 * first-order Greeks (Delta, Gamma, Vega, Theta, Rho) under the
 * Black-Scholes-Merton framework. Includes a Newton-Raphson/Bisection implied
 * volatility solver.
 *
 * Mathematical foundation:
 *   - Normal CDF: Abramowitz & Stegun rational approximation (26.2.17), error
 * < 7.5e-8.
 *   - BSM pricing: Closed-form European call/put with continuous dividend
 * yield.
 *   - IV Solver: Newton-Raphson with Bisection fallback for guaranteed
 * convergence.
 *
 * Design:
 *   - Header-only: include this file and compile. No linking required.
 *   - C++20: uses constexpr, inline, concepts-ready structure.
 *   - Polymorphic: abstract Option base with CallOption / PutOption
 * specializations.
 *   - Numerically stable: explicit edge-case guards for T->0 and sigma->0.
 *
 * @author FastGreeks Contributors
 * @version 2.0.0
 * @copyright MIT License
 */

#ifndef FAST_GREEKS_HPP
#define FAST_GREEKS_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace fast_greeks {

// ---------------------------------------------------------------------------
// Section 1: Numerical Constants
// ---------------------------------------------------------------------------

namespace constants {

/** @brief Minimum time-to-expiry before treating the option as expired. */
inline constexpr double MIN_TIME_TO_EXPIRY = 1.0e-8;

/** @brief Minimum volatility before treating the surface as deterministic. */
inline constexpr double MIN_VOLATILITY = 1.0e-8;

/** @brief Minimum allowable strike price. */
inline constexpr double MIN_STRIKE = 1.0e-8;

/** @brief Minimum allowable spot price. */
inline constexpr double MIN_SPOT = 1.0e-8;

/** @brief 1 / sqrt(2 * pi), pre-computed for the normal PDF. */
inline constexpr double INV_SQRT_2PI = 0.3989422804014327;

/** @brief Threshold beyond which N(x) saturates to 0 or 1. */
inline constexpr double LARGE_VALUE_THRESHOLD = 20.0;

/** @brief Machine epsilon for double-precision floating point. */
inline constexpr double EPSILON = std::numeric_limits<double>::epsilon();

/** @brief Mathematical constant pi. */
inline constexpr double PI = 3.14159265358979323846;

}  // namespace constants

// ---------------------------------------------------------------------------
// Section 2: Normal Distribution Utilities
// ---------------------------------------------------------------------------

namespace math {

/**
 * @brief Standard normal probability density function.
 *
 * Computes n(x) = (1 / sqrt(2*pi)) * exp(-0.5 * x^2).
 *
 * @param x Evaluation point.
 * @return The PDF value at x for the standard normal distribution.
 */
inline double norm_pdf(double x) noexcept {
  return constants::INV_SQRT_2PI * std::exp(-0.5 * x * x);
}

/**
 * @brief Standard normal cumulative distribution function.
 *
 * Uses the Abramowitz & Stegun rational approximation (formula 26.2.17)
 * with five polynomial terms. Maximum absolute error < 7.5e-8.
 *
 * Algorithm:
 *   1. Saturate to 0 or 1 for |x| > 20 to prevent overflow.
 *   2. Compute k = 1 / (1 + 0.2316419 * |x|).
 *   3. Evaluate the Horner-form polynomial in k.
 *   4. Apply symmetry: N(-x) = 1 - N(x).
 *
 * @param x Evaluation point.
 * @return P(X <= x) where X ~ N(0, 1).
 */
inline double norm_cdf(double x) noexcept {
  if (x > constants::LARGE_VALUE_THRESHOLD) return 1.0;
  if (x < -constants::LARGE_VALUE_THRESHOLD) return 0.0;

  const double abs_x = std::abs(x);
  const double k = 1.0 / (1.0 + 0.2316419 * abs_x);
  const double k2 = k * k;
  const double k3 = k2 * k;
  const double k4 = k2 * k2;
  const double k5 = k3 * k2;

  constexpr double a1 = 0.319381530;
  constexpr double a2 = -0.356563782;
  constexpr double a3 = 1.781477937;
  constexpr double a4 = -1.821255978;
  constexpr double a5 = 1.330274429;

  const double poly = a1 * k + a2 * k2 + a3 * k3 + a4 * k4 + a5 * k5;
  const double pdf_val = constants::INV_SQRT_2PI * std::exp(-0.5 * x * x);

  if (x >= 0.0) {
    return 1.0 - pdf_val * poly;
  }
  return pdf_val * poly;
}

}  // namespace math

// ---------------------------------------------------------------------------
// Section 3: BSM Building Blocks (d1, d2)
// ---------------------------------------------------------------------------

namespace detail {

/**
 * @brief Compute the d1 parameter of the Black-Scholes-Merton model.
 *
 * d1 = [ln(S/K) + (r - q + 0.5 * sigma^2) * T] / (sigma * sqrt(T))
 *
 * @param S     Spot price of the underlying asset.
 * @param K     Strike price.
 * @param T     Time to expiry in years.
 * @param r     Risk-free interest rate (annualized, continuous compounding).
 * @param sigma Annualized volatility.
 * @param q     Continuous dividend yield (default 0).
 * @return The d1 value.
 */
inline double d1(double S, double K, double T, double r, double sigma,
                 double q = 0.0) noexcept {
  const double sqrt_T = std::sqrt(T);
  return (std::log(S / K) + (r - q + 0.5 * sigma * sigma) * T) /
         (sigma * sqrt_T);
}

/**
 * @brief Compute the d2 parameter of the Black-Scholes-Merton model.
 *
 * d2 = d1 - sigma * sqrt(T)
 *
 * @param S     Spot price of the underlying asset.
 * @param K     Strike price.
 * @param T     Time to expiry in years.
 * @param r     Risk-free interest rate (annualized, continuous compounding).
 * @param sigma Annualized volatility.
 * @param q     Continuous dividend yield (default 0).
 * @return The d2 value.
 */
inline double d2(double S, double K, double T, double r, double sigma,
                 double q = 0.0) noexcept {
  return d1(S, K, T, r, sigma, q) - sigma * std::sqrt(T);
}

}  // namespace detail

// ---------------------------------------------------------------------------
// Section 4: Abstract Option Interface (Template Method Pattern)
// ---------------------------------------------------------------------------

/**
 * @brief Abstract base class defining the Option contract.
 *
 * Provides a polymorphic interface for European option pricing and Greeks
 * computation under the Black-Scholes-Merton framework. Concrete subclasses
 * (CallOption, PutOption) implement the pricing and Greek formulas specific
 * to their payoff structure.
 *
 * Usage follows the Template Method pattern: the base class defines the
 * interface and shared edge-case handling, while derived classes supply
 * the mathematical specialization.
 */
class Option {
 public:
  /**
   * @brief Construct an Option with the given market parameters.
   *
   * @param S     Spot price of the underlying asset (must be > 0).
   * @param K     Strike price (must be > 0).
   * @param T     Time to expiry in years (must be >= 0).
   * @param r     Risk-free interest rate (annualized).
   * @param sigma Annualized volatility (must be >= 0).
   * @param q     Continuous dividend yield (default 0).
   * @throws std::invalid_argument If S, K, or sigma is non-positive, or T is
   * negative.
   */
  Option(double S, double K, double T, double r, double sigma, double q = 0.0)
      : S_(S), K_(K), T_(T), r_(r), sigma_(sigma), q_(q) {
    validate();
  }

  virtual ~Option() = default;

  /** @brief Compute the theoretical price of this option. */
  virtual double price() const = 0;

  /** @brief Compute delta: dPrice/dS. */
  virtual double delta() const = 0;

  /** @brief Compute theta: dPrice/dT (per year). */
  virtual double theta() const = 0;

  /** @brief Compute rho: dPrice/dr (per 100% rate change). */
  virtual double rho() const = 0;

  /**
   * @brief Compute gamma: d^2Price/dS^2.
   *
   * Gamma is identical for calls and puts under BSM. Implemented in the
   * base class to avoid duplication.
   *
   * Gamma = exp(-q*T) * n(d1) / (S * sigma * sqrt(T))
   *
   * @return Gamma (always non-negative).
   */
  virtual double gamma() const {
    if (T_ < constants::MIN_TIME_TO_EXPIRY ||
        sigma_ < constants::MIN_VOLATILITY) {
      return 0.0;
    }
    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    const double sqrt_T = std::sqrt(T_);
    return std::exp(-q_ * T_) * math::norm_pdf(d1_val) / (S_ * sigma_ * sqrt_T);
  }

  /**
   * @brief Compute vega: dPrice/dSigma (per 100% vol change).
   *
   * Vega is identical for calls and puts under BSM. Implemented in the
   * base class to avoid duplication.
   *
   * Vega = S * exp(-q*T) * n(d1) * sqrt(T)
   *
   * @return Vega (always non-negative).
   */
  virtual double vega() const {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return 0.0;
    }
    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    const double sqrt_T = std::sqrt(T_);
    return S_ * std::exp(-q_ * T_) * math::norm_pdf(d1_val) * sqrt_T;
  }

  /** @brief Return the option type as a human-readable string. */
  virtual std::string type_name() const = 0;

  // -- Accessors --

  /** @brief Spot price. */
  double spot() const noexcept { return S_; }
  /** @brief Strike price. */
  double strike() const noexcept { return K_; }
  /** @brief Time to expiry in years. */
  double expiry() const noexcept { return T_; }
  /** @brief Risk-free rate. */
  double rate() const noexcept { return r_; }
  /** @brief Volatility. */
  double volatility() const noexcept { return sigma_; }
  /** @brief Dividend yield. */
  double dividend() const noexcept { return q_; }

 protected:
  double S_;      ///< Spot price.
  double K_;      ///< Strike price.
  double T_;      ///< Time to expiry (years).
  double r_;      ///< Risk-free rate.
  double sigma_;  ///< Volatility.
  double q_;      ///< Continuous dividend yield.

  /**
   * @brief Validate construction parameters.
   * @throws std::invalid_argument on invalid inputs.
   */
  void validate() const {
    if (S_ <= 0.0) throw std::invalid_argument("Spot price must be positive.");
    if (K_ <= 0.0)
      throw std::invalid_argument("Strike price must be positive.");
    if (T_ < 0.0)
      throw std::invalid_argument("Time to expiry must be non-negative.");
    if (sigma_ < 0.0)
      throw std::invalid_argument("Volatility must be non-negative.");
  }
};

// ---------------------------------------------------------------------------
// Section 5: CallOption
// ---------------------------------------------------------------------------

/**
 * @brief European call option under the Black-Scholes-Merton model.
 *
 * Payoff at expiry: max(S - K, 0).
 *
 * Pricing formula:
 *   C = S * exp(-q*T) * N(d1) - K * exp(-r*T) * N(d2)
 */
class CallOption final : public Option {
 public:
  using Option::Option;

  std::string type_name() const override { return "Call"; }

  /**
   * @brief Compute the BSM call price.
   *
   * Edge cases:
   *   - T < MIN_TIME_TO_EXPIRY: returns intrinsic value max(S - K, 0).
   *   - sigma < MIN_VOLATILITY: returns discounted forward payoff.
   *
   * @return Theoretical call option price.
   */
  double price() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return std::max(S_ - K_, 0.0);
    }
    if (sigma_ < constants::MIN_VOLATILITY) {
      const double forward = S_ * std::exp((r_ - q_) * T_);
      return std::exp(-r_ * T_) * std::max(forward - K_, 0.0);
    }

    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    const double d2_val = detail::d2(S_, K_, T_, r_, sigma_, q_);

    return S_ * std::exp(-q_ * T_) * math::norm_cdf(d1_val) -
           K_ * std::exp(-r_ * T_) * math::norm_cdf(d2_val);
  }

  /**
   * @brief Compute call delta.
   *
   * Delta_call = exp(-q*T) * N(d1)
   *
   * Range: [0, 1]. Represents the hedge ratio (shares per option contract).
   *
   * @return Call delta.
   */
  double delta() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return (S_ > K_) ? 1.0 : 0.0;
    }
    if (sigma_ < constants::MIN_VOLATILITY) {
      const double forward = S_ * std::exp((r_ - q_) * T_);
      return (forward > K_) ? std::exp(-q_ * T_) : 0.0;
    }

    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    return std::exp(-q_ * T_) * math::norm_cdf(d1_val);
  }

  /**
   * @brief Compute call theta (per year).
   *
   * Theta_call = -(S * n(d1) * sigma * exp(-q*T)) / (2*sqrt(T))
   *              + q * S * N(d1) * exp(-q*T)
   *              - r * K * exp(-r*T) * N(d2)
   *
   * Divide by 365 for per-calendar-day theta.
   *
   * @return Call theta (annualized, typically negative).
   */
  double theta() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return 0.0;
    }

    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    const double d2_val = detail::d2(S_, K_, T_, r_, sigma_, q_);
    const double sqrt_T = std::sqrt(T_);
    const double exp_qT = std::exp(-q_ * T_);
    const double exp_rT = std::exp(-r_ * T_);

    const double term1 =
        -(S_ * math::norm_pdf(d1_val) * sigma_ * exp_qT) / (2.0 * sqrt_T);
    const double term2 = q_ * S_ * math::norm_cdf(d1_val) * exp_qT;
    const double term3 = -r_ * K_ * exp_rT * math::norm_cdf(d2_val);

    return term1 + term2 + term3;
  }

  /**
   * @brief Compute call rho (per 100% rate change).
   *
   * Rho_call = K * T * exp(-r*T) * N(d2)
   *
   * Divide by 100 for per-1% rate change.
   *
   * @return Call rho (always non-negative).
   */
  double rho() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return 0.0;
    }
    if (sigma_ < constants::MIN_VOLATILITY) {
      const double forward = S_ * std::exp((r_ - q_) * T_);
      return (forward > K_) ? K_ * T_ * std::exp(-r_ * T_) : 0.0;
    }

    const double d2_val = detail::d2(S_, K_, T_, r_, sigma_, q_);
    return K_ * T_ * std::exp(-r_ * T_) * math::norm_cdf(d2_val);
  }
};

// ---------------------------------------------------------------------------
// Section 6: PutOption
// ---------------------------------------------------------------------------

/**
 * @brief European put option under the Black-Scholes-Merton model.
 *
 * Payoff at expiry: max(K - S, 0).
 *
 * Pricing formula:
 *   P = K * exp(-r*T) * N(-d2) - S * exp(-q*T) * N(-d1)
 */
class PutOption final : public Option {
 public:
  using Option::Option;

  std::string type_name() const override { return "Put"; }

  /**
   * @brief Compute the BSM put price.
   *
   * Edge cases:
   *   - T < MIN_TIME_TO_EXPIRY: returns intrinsic value max(K - S, 0).
   *   - sigma < MIN_VOLATILITY: returns discounted forward payoff.
   *
   * @return Theoretical put option price.
   */
  double price() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return std::max(K_ - S_, 0.0);
    }
    if (sigma_ < constants::MIN_VOLATILITY) {
      const double forward = S_ * std::exp((r_ - q_) * T_);
      return std::exp(-r_ * T_) * std::max(K_ - forward, 0.0);
    }

    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    const double d2_val = detail::d2(S_, K_, T_, r_, sigma_, q_);

    return K_ * std::exp(-r_ * T_) * math::norm_cdf(-d2_val) -
           S_ * std::exp(-q_ * T_) * math::norm_cdf(-d1_val);
  }

  /**
   * @brief Compute put delta.
   *
   * Delta_put = exp(-q*T) * (N(d1) - 1) = -exp(-q*T) * N(-d1)
   *
   * Range: [-1, 0].
   *
   * @return Put delta.
   */
  double delta() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return (S_ < K_) ? -1.0 : 0.0;
    }
    if (sigma_ < constants::MIN_VOLATILITY) {
      const double forward = S_ * std::exp((r_ - q_) * T_);
      return (forward < K_) ? -std::exp(-q_ * T_) : 0.0;
    }

    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    return std::exp(-q_ * T_) * (math::norm_cdf(d1_val) - 1.0);
  }

  /**
   * @brief Compute put theta (per year).
   *
   * Theta_put = -(S * n(d1) * sigma * exp(-q*T)) / (2*sqrt(T))
   *             - q * S * N(-d1) * exp(-q*T)
   *             + r * K * exp(-r*T) * N(-d2)
   *
   * Divide by 365 for per-calendar-day theta.
   *
   * @return Put theta (annualized).
   */
  double theta() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return 0.0;
    }

    const double d1_val = detail::d1(S_, K_, T_, r_, sigma_, q_);
    const double d2_val = detail::d2(S_, K_, T_, r_, sigma_, q_);
    const double sqrt_T = std::sqrt(T_);
    const double exp_qT = std::exp(-q_ * T_);
    const double exp_rT = std::exp(-r_ * T_);

    const double term1 =
        -(S_ * math::norm_pdf(d1_val) * sigma_ * exp_qT) / (2.0 * sqrt_T);
    const double term2 = -q_ * S_ * math::norm_cdf(-d1_val) * exp_qT;
    const double term3 = r_ * K_ * exp_rT * math::norm_cdf(-d2_val);

    return term1 + term2 + term3;
  }

  /**
   * @brief Compute put rho (per 100% rate change).
   *
   * Rho_put = -K * T * exp(-r*T) * N(-d2)
   *
   * Divide by 100 for per-1% rate change.
   *
   * @return Put rho (always non-positive).
   */
  double rho() const override {
    if (T_ < constants::MIN_TIME_TO_EXPIRY) {
      return 0.0;
    }
    if (sigma_ < constants::MIN_VOLATILITY) {
      const double forward = S_ * std::exp((r_ - q_) * T_);
      return (forward < K_) ? -K_ * T_ * std::exp(-r_ * T_) : 0.0;
    }

    const double d2_val = detail::d2(S_, K_, T_, r_, sigma_, q_);
    return -K_ * T_ * std::exp(-r_ * T_) * math::norm_cdf(-d2_val);
  }
};

// ---------------------------------------------------------------------------
// Section 7: Free-Standing Pricing and Greeks Functions
// ---------------------------------------------------------------------------

/**
 * @brief Namespace containing free-standing BSM pricing and Greeks functions.
 *
 * These are thin, non-virtual, inlineable wrappers that mirror the original
 * Python API. Use these for maximum throughput in tight loops where virtual
 * dispatch overhead is undesirable.
 */
namespace bsm {

/**
 * @brief BSM European call price.
 *
 * C = S * exp(-q*T) * N(d1) - K * exp(-r*T) * N(d2)
 *
 * @param S     Spot price.
 * @param K     Strike price.
 * @param T     Time to expiry (years).
 * @param r     Risk-free rate.
 * @param sigma Volatility.
 * @param q     Dividend yield (default 0).
 * @return Call option price.
 */
inline double price_call(double S, double K, double T, double r, double sigma,
                         double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) {
    return std::max(S - K, 0.0);
  }
  if (sigma < constants::MIN_VOLATILITY) {
    const double fwd = S * std::exp((r - q) * T);
    return std::exp(-r * T) * std::max(fwd - K, 0.0);
  }
  const double d1v = detail::d1(S, K, T, r, sigma, q);
  const double d2v = detail::d2(S, K, T, r, sigma, q);
  return S * std::exp(-q * T) * math::norm_cdf(d1v) -
         K * std::exp(-r * T) * math::norm_cdf(d2v);
}

/**
 * @brief BSM European put price.
 *
 * P = K * exp(-r*T) * N(-d2) - S * exp(-q*T) * N(-d1)
 *
 * @param S     Spot price.
 * @param K     Strike price.
 * @param T     Time to expiry (years).
 * @param r     Risk-free rate.
 * @param sigma Volatility.
 * @param q     Dividend yield (default 0).
 * @return Put option price.
 */
inline double price_put(double S, double K, double T, double r, double sigma,
                        double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) {
    return std::max(K - S, 0.0);
  }
  if (sigma < constants::MIN_VOLATILITY) {
    const double fwd = S * std::exp((r - q) * T);
    return std::exp(-r * T) * std::max(K - fwd, 0.0);
  }
  const double d1v = detail::d1(S, K, T, r, sigma, q);
  const double d2v = detail::d2(S, K, T, r, sigma, q);
  return K * std::exp(-r * T) * math::norm_cdf(-d2v) -
         S * std::exp(-q * T) * math::norm_cdf(-d1v);
}

/**
 * @brief Call delta: exp(-q*T) * N(d1).
 * @return Delta in [0, 1].
 */
inline double delta_call(double S, double K, double T, double r, double sigma,
                         double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) return (S > K) ? 1.0 : 0.0;
  if (sigma < constants::MIN_VOLATILITY) {
    const double fwd = S * std::exp((r - q) * T);
    return (fwd > K) ? std::exp(-q * T) : 0.0;
  }
  return std::exp(-q * T) * math::norm_cdf(detail::d1(S, K, T, r, sigma, q));
}

/**
 * @brief Put delta: exp(-q*T) * (N(d1) - 1).
 * @return Delta in [-1, 0].
 */
inline double delta_put(double S, double K, double T, double r, double sigma,
                        double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) return (S < K) ? -1.0 : 0.0;
  if (sigma < constants::MIN_VOLATILITY) {
    const double fwd = S * std::exp((r - q) * T);
    return (fwd < K) ? -std::exp(-q * T) : 0.0;
  }
  return std::exp(-q * T) *
         (math::norm_cdf(detail::d1(S, K, T, r, sigma, q)) - 1.0);
}

/**
 * @brief Gamma (identical for calls and puts).
 *
 * Gamma = exp(-q*T) * n(d1) / (S * sigma * sqrt(T))
 *
 * @return Gamma (always non-negative).
 */
inline double gamma(double S, double K, double T, double r, double sigma,
                    double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY || sigma < constants::MIN_VOLATILITY)
    return 0.0;
  const double d1v = detail::d1(S, K, T, r, sigma, q);
  return std::exp(-q * T) * math::norm_pdf(d1v) / (S * sigma * std::sqrt(T));
}

/**
 * @brief Vega (identical for calls and puts).
 *
 * Vega = S * exp(-q*T) * n(d1) * sqrt(T)
 *
 * @return Vega per 100% volatility change (always non-negative).
 */
inline double vega(double S, double K, double T, double r, double sigma,
                   double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) return 0.0;
  const double d1v = detail::d1(S, K, T, r, sigma, q);
  return S * std::exp(-q * T) * math::norm_pdf(d1v) * std::sqrt(T);
}

/**
 * @brief Call theta (per year).
 *
 * Theta_call = -(S*n(d1)*sigma*exp(-qT)) / (2*sqrt(T))
 *              + q*S*N(d1)*exp(-qT)
 *              - r*K*exp(-rT)*N(d2)
 *
 * @return Annualized call theta (typically negative).
 */
inline double theta_call(double S, double K, double T, double r, double sigma,
                         double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) return 0.0;
  const double d1v = detail::d1(S, K, T, r, sigma, q);
  const double d2v = detail::d2(S, K, T, r, sigma, q);
  const double sqrt_T = std::sqrt(T);
  const double exp_qT = std::exp(-q * T);
  const double exp_rT = std::exp(-r * T);
  return -(S * math::norm_pdf(d1v) * sigma * exp_qT) / (2.0 * sqrt_T) +
         q * S * math::norm_cdf(d1v) * exp_qT -
         r * K * exp_rT * math::norm_cdf(d2v);
}

/**
 * @brief Put theta (per year).
 *
 * Theta_put = -(S*n(d1)*sigma*exp(-qT)) / (2*sqrt(T))
 *             - q*S*N(-d1)*exp(-qT)
 *             + r*K*exp(-rT)*N(-d2)
 *
 * @return Annualized put theta.
 */
inline double theta_put(double S, double K, double T, double r, double sigma,
                        double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) return 0.0;
  const double d1v = detail::d1(S, K, T, r, sigma, q);
  const double d2v = detail::d2(S, K, T, r, sigma, q);
  const double sqrt_T = std::sqrt(T);
  const double exp_qT = std::exp(-q * T);
  const double exp_rT = std::exp(-r * T);
  return -(S * math::norm_pdf(d1v) * sigma * exp_qT) / (2.0 * sqrt_T) -
         q * S * math::norm_cdf(-d1v) * exp_qT +
         r * K * exp_rT * math::norm_cdf(-d2v);
}

/**
 * @brief Call rho (per 100% rate change).
 *
 * Rho_call = K * T * exp(-r*T) * N(d2)
 *
 * @return Call rho (always non-negative).
 */
inline double rho_call(double S, double K, double T, double r, double sigma,
                       double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) return 0.0;
  if (sigma < constants::MIN_VOLATILITY) {
    const double fwd = S * std::exp((r - q) * T);
    return (fwd > K) ? K * T * std::exp(-r * T) : 0.0;
  }
  return K * T * std::exp(-r * T) *
         math::norm_cdf(detail::d2(S, K, T, r, sigma, q));
}

/**
 * @brief Put rho (per 100% rate change).
 *
 * Rho_put = -K * T * exp(-r*T) * N(-d2)
 *
 * @return Put rho (always non-positive).
 */
inline double rho_put(double S, double K, double T, double r, double sigma,
                      double q = 0.0) noexcept {
  if (T < constants::MIN_TIME_TO_EXPIRY) return 0.0;
  if (sigma < constants::MIN_VOLATILITY) {
    const double fwd = S * std::exp((r - q) * T);
    return (fwd < K) ? -K * T * std::exp(-r * T) : 0.0;
  }
  return -K * T * std::exp(-r * T) *
         math::norm_cdf(-detail::d2(S, K, T, r, sigma, q));
}

}  // namespace bsm

// ---------------------------------------------------------------------------
// Section 8: Implied Volatility Solver
// ---------------------------------------------------------------------------

/**
 * @brief Static implied volatility solver for European options.
 *
 * Given a market-observed price V_market, solves for the volatility sigma such
 * that BSM(sigma) = V_market. Uses Newton-Raphson iteration with Vega as the
 * derivative, falling back to Bisection when Newton steps leave the valid
 * bracket or Vega is too small.
 *
 * Convergence:
 *   - Newton-Raphson: quadratic convergence near the root.
 *   - Bisection fallback: linear convergence, guaranteed to converge.
 *   - Combined: robust across the entire volatility surface.
 */
class IVSolver {
 public:
  IVSolver() = delete;

  /**
   * @brief Solve for implied volatility of a European call option.
   *
   * @param market_price Observed market price of the call (must be positive).
   * @param S            Spot price.
   * @param K            Strike price.
   * @param T            Time to expiry (years, must be > 0).
   * @param r            Risk-free rate.
   * @param q            Dividend yield (default 0).
   * @param tol          Convergence tolerance on price (default 1e-10).
   * @param max_iter     Maximum Newton-Raphson iterations (default 100).
   * @return Implied volatility sigma, or NaN if convergence fails.
   * @throws std::invalid_argument If market_price is non-positive or T <= 0.
   */
  static double call(double market_price, double S, double K, double T,
                     double r, double q = 0.0, double tol = 1.0e-10,
                     std::uint32_t max_iter = 100) {
    validate_inputs(market_price, S, K, T);
    return solve(market_price, S, K, T, r, q, true, tol, max_iter);
  }

  /**
   * @brief Solve for implied volatility of a European put option.
   *
   * @param market_price Observed market price of the put (must be positive).
   * @param S            Spot price.
   * @param K            Strike price.
   * @param T            Time to expiry (years, must be > 0).
   * @param r            Risk-free rate.
   * @param q            Dividend yield (default 0).
   * @param tol          Convergence tolerance on price (default 1e-10).
   * @param max_iter     Maximum Newton-Raphson iterations (default 100).
   * @return Implied volatility sigma, or NaN if convergence fails.
   * @throws std::invalid_argument If market_price is non-positive or T <= 0.
   */
  static double put(double market_price, double S, double K, double T, double r,
                    double q = 0.0, double tol = 1.0e-10,
                    std::uint32_t max_iter = 100) {
    validate_inputs(market_price, S, K, T);
    return solve(market_price, S, K, T, r, q, false, tol, max_iter);
  }

 private:
  /**
   * @brief Validate solver inputs.
   * @throws std::invalid_argument On invalid parameters.
   */
  static void validate_inputs(double market_price, double S, double K,
                              double T) {
    if (market_price <= 0.0)
      throw std::invalid_argument("Market price must be positive.");
    if (S <= 0.0) throw std::invalid_argument("Spot price must be positive.");
    if (K <= 0.0) throw std::invalid_argument("Strike price must be positive.");
    if (T <= 0.0)
      throw std::invalid_argument(
          "Time to expiry must be positive for IV solving.");
  }

  /**
   * @brief Core solver: Newton-Raphson with Bisection fallback.
   *
   * Algorithm:
   *   1. Initialize sigma = 0.25 (typical starting guess).
   *   2. Maintain a bracket [sigma_lo, sigma_hi] for Bisection safety.
   *   3. On each iteration:
   *      a. Compute BSM price and Vega at current sigma.
   *      b. If Vega is large enough, take a Newton step.
   *      c. If Newton step escapes the bracket, use a Bisection step instead.
   *      d. Update the bracket based on the sign of the pricing error.
   *   4. Converge when |price_error| < tol.
   *
   * @param market_price Target price.
   * @param S            Spot.
   * @param K            Strike.
   * @param T            Expiry.
   * @param r            Rate.
   * @param q            Dividend yield.
   * @param is_call      True for call, false for put.
   * @param tol          Convergence tolerance.
   * @param max_iter     Iteration cap.
   * @return Implied volatility, or NaN on failure.
   */
  static double solve(double market_price, double S, double K, double T,
                      double r, double q, bool is_call, double tol,
                      std::uint32_t max_iter) noexcept {
    double sigma = 0.25;
    double sigma_lo = 1.0e-6;
    double sigma_hi = 10.0;

    constexpr double MIN_VEGA = 1.0e-12;

    for (std::uint32_t i = 0; i < max_iter; ++i) {
      const double model_price = is_call ? bsm::price_call(S, K, T, r, sigma, q)
                                         : bsm::price_put(S, K, T, r, sigma, q);

      const double diff = model_price - market_price;

      if (std::abs(diff) < tol) {
        return sigma;
      }

      // Update bracket
      if (diff > 0.0) {
        sigma_hi = sigma;
      } else {
        sigma_lo = sigma;
      }

      const double v = bsm::vega(S, K, T, r, sigma, q);

      if (v > MIN_VEGA) {
        // Newton-Raphson step
        const double sigma_new = sigma - diff / v;

        // Accept Newton step only if it stays within the bracket
        if (sigma_new > sigma_lo && sigma_new < sigma_hi) {
          sigma = sigma_new;
          continue;
        }
      }

      // Bisection fallback
      sigma = 0.5 * (sigma_lo + sigma_hi);
    }

    // Failed to converge
    return std::numeric_limits<double>::quiet_NaN();
  }
};

}  // namespace fast_greeks

#endif  // FAST_GREEKS_HPP
