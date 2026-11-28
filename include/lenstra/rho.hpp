#pragma once
// Pollard rho (T1.3 baseline Floyd; T3.3 Brent with batched gcd).
#include <optional>

#include <gmpxx.h>

namespace lenstra {

/// A divisor d with 1 < d < n, or nullopt.
std::optional<mpz_class> pollard_rho(const mpz_class& n);

}  // namespace lenstra
