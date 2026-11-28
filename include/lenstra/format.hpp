#pragma once
// Text and JSON output (T1.4).
#include <string>

#include <gmpxx.h>

#include "lenstra/factor.hpp"

namespace lenstra {

enum class Base { Bin, Oct, Dec, Hex };

/// Python-style: lowercase with prefix (0b / 0o / 0x); no prefix for Dec.
std::string format_number(const mpz_class& n, Base base);

/// "N = p^e * q  (composite, verified with Miller-Rabin)" (two spaces before
/// the parenthesis) or "N is prime (Miller-Rabin)."
std::string format_result(const mpz_class& n, const Factors& factors, Base base);

/// "Could not factorize N with b1=... and ... curves. Try larger values."
std::string format_failure(const mpz_class& n, const Options& options, Base base);

/// One JSON document, fields in this order: number, prime, factors, b1, curves, seconds.
/// `number` is an arbitrary-precision JSON integer; `factors` keys are decimal strings.
std::string json_success(const mpz_class& n, const Factors& factors, const Options& options,
                         double seconds);

/// {"number": N, "factored": false, "error": "..."}
std::string json_failure(const mpz_class& n, const std::string& error);

}  // namespace lenstra
