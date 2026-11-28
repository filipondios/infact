// T1.1 Primality.
//
// GMP 6.3.0's mpz_probab_prime_p(n, reps) runs a Baillie-PSW test and then
// (reps - 24) extra Miller-Rabin rounds. For n < 2^64 BPSW has no known
// counterexample (and none exists, it was verified exhaustively), so the answer
// is exact there. The extra rounds use bases drawn from an internal
// pseudo-random state seeded by GMP: they do NOT depend on --seed.
#include "lenstra/primality.hpp"

#include <climits>

namespace lenstra {

bool is_prime(const mpz_class& n, unsigned rounds) {
  if (n < 2) return false;
  constexpr unsigned long kBpswReps = 24;  // reps <= 24 means "BPSW only, no extra rounds"
  const unsigned long reps = kBpswReps + static_cast<unsigned long>(rounds);
  // Saturate instead of overflowing int.
  const int capped = reps > static_cast<unsigned long>(INT_MAX) ? INT_MAX : static_cast<int>(reps);
  return mpz_probab_prime_p(n.get_mpz_t(), capped) != 0;
}

}  // namespace lenstra
