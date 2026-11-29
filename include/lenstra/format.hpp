#pragma once

#include "lenstra/factor.hpp"
#include <gmpxx.h>
#include <string>

namespace lenstra {

enum class Base { Bin, Oct, Dec, Hex };

/// Lowercase with prefix (0b / 0o / 0x); no prefix for Dec.
std::string format_number(const mpz_class &n, Base base);

/// "N = p^e * q  (composite, verified with Miller-Rabin)" (two spaces before
/// the parenthesis) or "N is prime (Miller-Rabin)."
std::string format_result(const mpz_class &n, const Factors &factors,
                          Base base);

/// Failure message: the original wording when nothing was found, otherwise the
/// known primes, `[C<digits>]` placeholders for unfactored cofactors and the
/// parameter suggestion. A partial result is shown whenever there are primes or
/// the cofactors differ from {n}; cofactors are written in `base`. The b1 and
/// curves quoted are those of the last ECM run actually attempted
/// (`result.last_ecm`), falling back to `options` when none ran.
std::string format_failure(const mpz_class &n, const Result &result,
                           const Options &options, Base base);

/// One JSON document, fields in this order: number, prime, factors and then
/// - without auto-scaling: b1, curves (the configured budget);
/// - with auto-scaling: factor_bounds, mapping each prime found by ECM to the
///   [B1, B2] actually used. Primes found by trial division, rho, perfect
///   powers or primality are not attributed any bounds.
/// `number` is an arbitrary-precision JSON integer; `factors` keys are decimal
/// strings.
std::string json_success(const mpz_class &n, const Result &result,
                         const Options &options);

/// {"number": N, "factored": false, "error": "..."}, plus `factors` and
/// `unfactored` (decimal) whenever a partial result exists, i.e. there are
/// primes or the cofactors differ from {n}.
std::string json_failure(const mpz_class &n, const std::string &error,
                         const Result &result);

} // namespace lenstra
