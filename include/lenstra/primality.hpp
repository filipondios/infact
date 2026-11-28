#pragma once
// Primality test (T1.1), backed by mpz_probab_prime_p.
#include <gmpxx.h>

namespace lenstra {

/// false for n < 2. For n < 2^64 the result is exact (BPSW has no known
/// counterexample there); above that it is "probably prime".
bool is_prime(const mpz_class& n, unsigned rounds = 40);

}  // namespace lenstra
