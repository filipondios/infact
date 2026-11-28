#pragma once
#include <gmpxx.h>

#include <optional>

namespace lenstra {

/// A divisor d with 1 < d < n, or nullopt.
std::optional<mpz_class> pollard_rho(const mpz_class &n);

} // namespace lenstra
