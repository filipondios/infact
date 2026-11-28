#pragma once
// Perfect powers (T2.4).
#include <optional>

#include <gmpxx.h>

namespace lenstra {

/// If n = r^k with k >= 2 (k prime), return r; otherwise nullopt.
std::optional<mpz_class> perfect_power_root(const mpz_class& n);

}  // namespace lenstra
