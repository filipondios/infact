#pragma once

#include "lenstra/rng.hpp"
#include <gmpxx.h>
#include <optional>

namespace lenstra {

/// A divisor d with 1 < d < n, or nullopt when the iteration budget runs out.
/// Brent's variant with batched gcd; `budget` counts polynomial evaluations.
std::optional<mpz_class> pollard_rho(const mpz_class &n, Rng &rng,
                                     unsigned long budget = 100000);

} // namespace lenstra
