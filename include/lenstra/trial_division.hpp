#pragma once
// Trial division (T1.3 baseline; T3.2 changes the interface to (factors, cofactor)).
#include <optional>

#include <gmpxx.h>

namespace lenstra {

/// Smallest divisor in 2..min(n, 1001)-1,
/// or nullopt. Port of the original loop.
std::optional<mpz_class> trial_division(const mpz_class& n);

}  // namespace lenstra
