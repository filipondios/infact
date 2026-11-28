#pragma once
#include <gmpxx.h>

#include <optional>

namespace lenstra {

/// Smallest divisor in 2..min(n, 1001)-1,
/// or nullopt. Port of the original loop.
std::optional<mpz_class> trial_division(const mpz_class &n);

} // namespace lenstra
