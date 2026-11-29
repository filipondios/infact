#include "lenstra/perfect_power.hpp"

namespace lenstra {

std::optional<mpz_class> perfect_power_root(const mpz_class &n) {
  if (n < 4 || mpz_perfect_power_p(n.get_mpz_t()) == 0)
    return std::nullopt;

  const mp_bitcnt_t max_exponent = mpz_sizeinbase(n.get_mpz_t(), 2);
  mpz_class root, exponent_value;

  for (unsigned long k = 2; k <= max_exponent; ++k) {
    exponent_value = k;
    if (mpz_probab_prime_p(exponent_value.get_mpz_t(), 25) == 0)
      continue;
    if (mpz_root(root.get_mpz_t(), n.get_mpz_t(), k) == 0)
      continue;
    if (root > 1)
      return root;
  }
  return std::nullopt;
}

} // namespace lenstra
