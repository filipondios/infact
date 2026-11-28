#pragma once
// Elliptic-curve factorization (T1.3 baseline; T3.4+ Montgomery, stage 2).
#include <iosfwd>
#include <optional>

#include <gmpxx.h>

#include "lenstra/factor.hpp"  // Options
#include "lenstra/rng.hpp"

namespace lenstra {

/// A divisor d with 1 < d < n, or nullopt after options.curves curves.
/// Verbose output (one line per curve) goes to `log`.
std::optional<mpz_class> ecm(const mpz_class& n, const Options& options, Rng& rng,
                             std::ostream& log);

}  // namespace lenstra
