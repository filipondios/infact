// T1.3 Trial division: port of the first loop of _find_factor (baseline, see T3.2).
#include "lenstra/trial_division.hpp"

namespace lenstra {

std::optional<mpz_class> trial_division(const mpz_class& n) {
  // Divisors 2 .. min(n, 1001) - 1.
  const mpz_class limit = n < 1001 ? n : mpz_class(1001);
  for (unsigned long p = 2; limit > p; ++p) {
    if (mpz_divisible_ui_p(n.get_mpz_t(), p)) return mpz_class(p);
  }
  return std::nullopt;
}

}  // namespace lenstra
