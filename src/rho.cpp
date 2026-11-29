#include "lenstra/rho.hpp"

#include <algorithm>

namespace lenstra {

std::optional<mpz_class> pollard_rho(const mpz_class &n, Rng &rng,
                                     unsigned long budget) {
  if (n < 4)
    return std::nullopt;

  if (mpz_even_p(n.get_mpz_t()))
    return mpz_class(2);

  constexpr unsigned long kBatch = 128;
  unsigned long used = 0;
  mpz_class step_value, diff, q, d;

  while (used < budget) {
    const mpz_class c = rng.between(1, n - 1);
    auto step = [&](mpz_class &v) {
      mpz_mul(v.get_mpz_t(), v.get_mpz_t(), v.get_mpz_t());
      mpz_add(v.get_mpz_t(), v.get_mpz_t(), c.get_mpz_t());
      mpz_mod(v.get_mpz_t(), v.get_mpz_t(), n.get_mpz_t());
      ++used;
    };

    mpz_class y = 2, x = 2, ys = 2;
    q = 1;
    d = 1;
    unsigned long r = 1;

    while (d == 1 && used < budget) {
      x = y;
      q = 1;

      for (unsigned long i = 0; i < r && used < budget; ++i)
        step(y);

      unsigned long k = 0;
      while (k < r && d == 1 && used < budget) {
        ys = y;
        const unsigned long steps = std::min(kBatch, r - k);

        for (unsigned long i = 0; i < steps && used < budget; ++i) {
          step(y);
          mpz_sub(diff.get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
          mpz_abs(diff.get_mpz_t(), diff.get_mpz_t());
          mpz_mul(q.get_mpz_t(), q.get_mpz_t(), diff.get_mpz_t());
          mpz_mod(q.get_mpz_t(), q.get_mpz_t(), n.get_mpz_t());
        }

        mpz_gcd(d.get_mpz_t(), q.get_mpz_t(), n.get_mpz_t());
        k += steps;
      }
      r *= 2;
    }

    if (d == n) {
      // All factors fell in one batch: replay it one step at a time from `ys`.
      d = 1;
      while (d == 1 && used < budget) {
        step(ys);
        mpz_sub(diff.get_mpz_t(), x.get_mpz_t(), ys.get_mpz_t());
        mpz_abs(diff.get_mpz_t(), diff.get_mpz_t());
        mpz_gcd(d.get_mpz_t(), diff.get_mpz_t(), n.get_mpz_t());
      }
    }

    if (d > 1 && d < n)
      return d;
  }
  return std::nullopt;
}

} // namespace lenstra
