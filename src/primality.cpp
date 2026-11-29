#include "lenstra/primality.hpp"
#include <climits>

namespace lenstra {

bool is_prime(const mpz_class &n, unsigned rounds) {
  if (n < 2)
    return false;
  constexpr unsigned long kBpswReps =
      24; // reps <= 24 means "BPSW only, no extra rounds"
  const unsigned long reps = kBpswReps + static_cast<unsigned long>(rounds);
  // Saturate instead of overflowing int.
  const int capped = reps > static_cast<unsigned long>(INT_MAX)
                         ? INT_MAX
                         : static_cast<int>(reps);
  return mpz_probab_prime_p(n.get_mpz_t(), capped) != 0;
}

} // namespace lenstra
