#pragma once
#include <gmpxx.h>

#include <iosfwd>
#include <optional>

#include "lenstra/factor.hpp" // Options
#include "lenstra/rng.hpp"

namespace lenstra {

/// Product of the highest power of each prime <= b1, i.e. lcm(1..b1).
mpz_class ecm_multiplier(unsigned long b1);

/// A divisor d with 1 < d < n, or nullopt after options.curves curves.
/// Verbose output (one line per curve) goes to `log`.
std::optional<mpz_class> ecm(const mpz_class &n, const Options &options, Rng &rng,
                             std::ostream &log, std::optional<unsigned> *winner = nullptr);

} // namespace lenstra
