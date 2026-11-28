#pragma once
#include <gmpxx.h>

#include <string>

#include "lenstra/factor.hpp"

namespace lenstra {

enum class Base { Bin, Oct, Dec, Hex };

/// Lowercase with prefix (0b / 0o / 0x); no prefix for Dec.
std::string format_number(const mpz_class &n, Base base);

/// "N = p^e * q  (composite, verified with Miller-Rabin)" (two spaces before
/// the parenthesis) or "N is prime (Miller-Rabin)."
std::string format_result(const mpz_class &n, const Factors &factors, Base base);

/// Failure message: the original wording when nothing was found, otherwise the
/// known primes, `[C<digits>]` placeholders for unfactored cofactors and the
/// parameter suggestion.
std::string format_failure(const mpz_class &n, const Result &result, const Options &options,
                           Base base);

/// One JSON document, fields in this order: number, prime, factors, b1, curves.
/// `number` is an arbitrary-precision JSON integer; `factors` keys are decimal strings.
/// With auto-scaling, `factor_bounds` maps each prime to [B1, B2] that found it.
std::string json_success(const mpz_class &n, const Factors &factors, const Options &options,
                         const std::map<mpz_class, FactorBounds> &bounds = {});

/// {"number": N, "factored": false, "error": "..."}, plus `factors` and
/// `unfactored` when partial results exist.
std::string json_failure(const mpz_class &n, const std::string &error, const Result &result);

} // namespace lenstra
