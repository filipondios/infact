// T1.3 Pollard rho: port of _pollard_rho (Floyd, one gcd per iteration; see T3.3).
#include "lenstra/rho.hpp"

namespace lenstra {

std::optional<mpz_class> pollard_rho(const mpz_class& n) {
  if (n < 4) return std::nullopt;
  if (mpz_even_p(n.get_mpz_t())) return mpz_class(2);

  constexpr unsigned kMaxC = 10;
  constexpr unsigned kIterations = 10000;
  mpz_class x, y, diff, d;

  for (unsigned c = 1; c <= kMaxC; ++c) {
    x = 2;
    y = 2;
    d = 1;
    for (unsigned i = 0; i < kIterations; ++i) {
      mpz_mul(x.get_mpz_t(), x.get_mpz_t(), x.get_mpz_t());
      mpz_add_ui(x.get_mpz_t(), x.get_mpz_t(), c);
      mpz_mod(x.get_mpz_t(), x.get_mpz_t(), n.get_mpz_t());
      for (int step = 0; step < 2; ++step) {
        mpz_mul(y.get_mpz_t(), y.get_mpz_t(), y.get_mpz_t());
        mpz_add_ui(y.get_mpz_t(), y.get_mpz_t(), c);
        mpz_mod(y.get_mpz_t(), y.get_mpz_t(), n.get_mpz_t());
      }
      mpz_sub(diff.get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
      mpz_gcd(d.get_mpz_t(), diff.get_mpz_t(), n.get_mpz_t());  // gcd ignores the sign
      if (d != 1) break;
    }
    if (d > 1 && d < n) return d;
  }
  return std::nullopt;
}

}  // namespace lenstra
