#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include <sstream>
#include <utility>

#include "lenstra/ecm.hpp"
#include "lenstra/montgomery.hpp"
#include "lenstra/rng.hpp"

namespace {

struct AffinePoint {
  mpz_class x, y;
  bool inf = false;
};

mpz_class reduced(const mpz_class &v, const mpz_class &p) {
  mpz_class out;
  mpz_mod(out.get_mpz_t(), v.get_mpz_t(), p.get_mpz_t());
  return out;
}

mpz_class inverse(const mpz_class &v, const mpz_class &p) {
  mpz_class out;
  REQUIRE(mpz_invert(out.get_mpz_t(), v.get_mpz_t(), p.get_mpz_t()) != 0);
  return out;
}

AffinePoint add_affine(const AffinePoint &p, const AffinePoint &q, const mpz_class &a,
                       const mpz_class &modulus) {
  if (p.inf)
    return q;
  if (q.inf)
    return p;
  mpz_class num, den;
  if (p.x == q.x) {
    if (p.y != q.y)
      return {0, 0, true};
    num = 3 * p.x * p.x + 2 * a * p.x + 1;
    den = 2 * p.y;
  } else {
    num = q.y - p.y;
    den = q.x - p.x;
  }
  const mpz_class lambda = reduced(num * inverse(den, modulus), modulus);
  const mpz_class x = reduced(lambda * lambda - a - p.x - q.x, modulus);
  const mpz_class y = reduced(lambda * (p.x - x) - p.y, modulus);
  return {x, y, false};
}

AffinePoint mul_affine(AffinePoint p, mpz_class k, const mpz_class &a, const mpz_class &modulus) {
  AffinePoint total{0, 0, true};
  while (k > 0) {
    if (mpz_odd_p(k.get_mpz_t()))
      total = add_affine(total, p, a, modulus);
    p = add_affine(p, p, a, modulus);
    k >>= 1;
  }
  return total;
}

} // namespace

TEST_CASE("Montgomery XZ ladder agrees with the affine reference", "[montgomery]") {
  const std::pair<long, long> cases[] = {{101, 6}, {103, 6}, {1009, 12}, {10007, 9}};
  for (const auto &[prime, sigma] : cases) {
    const mpz_class p(prime);
    const auto made = lenstra::suyama(p, mpz_class(sigma));
    REQUIRE(made.params.has_value());
    REQUIRE_FALSE(made.factor.has_value());
    const auto &params = *made.params;

    const mpz_class a = reduced(4 * params.a24 - 2, p);
    const mpz_class base_x = reduced(params.x * inverse(params.z, p), p);
    const mpz_class rhs = reduced(base_x * base_x * base_x + a * base_x * base_x + base_x, p);
    mpz_class base_y;
    for (long y = 0; y < prime; ++y) {
      mpz_class candidate(y);
      if (reduced(candidate * candidate, p) == rhs) {
        base_y = candidate;
        break;
      }
    }
    REQUIRE(reduced(base_y * base_y, p) == rhs);

    for (unsigned long k : {1UL, 2UL, 5UL, 17UL}) {
      const auto ladder = lenstra::montgomery_ladder(p, params, mpz_class(k));
      REQUIRE_FALSE(ladder.factor.has_value());
      const mpz_class got = reduced(ladder.x * inverse(ladder.z, p), p);
      const auto expected = mul_affine({base_x, base_y, false}, mpz_class(k), a, p);
      INFO("p = " << p << ", k = " << k);
      REQUIRE(got == expected.x);
    }
  }
}

TEST_CASE("gcd == n recovery returns a factor on a fixed seed", "[montgomery][ecm]") {
  // 1001 = 7 * 11 * 13, seed 1: without replaying the block the gcd is all of n.
  lenstra::Options options;
  options.b1 = 10;
  options.curves = 1;
  lenstra::Rng rng{mpz_class(1)};
  std::ostringstream log;
  const auto d = lenstra::ecm(mpz_class(1001), options, rng, log);
  REQUIRE(d.has_value());
  REQUIRE(*d > 1);
  REQUIRE(*d < 1001);
  REQUIRE(1001 % *d == 0);
}

TEST_CASE("stage 2 finds a factor that stage 1 misses", "[montgomery][ecm]") {
  const mpz_class n("1009003027"); // 1009 * 1000003
  lenstra::Options options;
  options.b1 = 100;
  options.curves = 1;

  options.b2 = 0;
  std::ostringstream quiet_log;
  lenstra::Rng quiet_rng{mpz_class(25)};
  REQUIRE_FALSE(lenstra::ecm(n, options, quiet_rng, quiet_log).has_value());

  options.b2 = 20000;
  std::ostringstream log;
  lenstra::Rng rng{mpz_class(25)};
  const auto d = lenstra::ecm(n, options, rng, log);
  REQUIRE(d.has_value());
  REQUIRE(*d == 1009);
}

TEST_CASE("Suyama reports a factor when the denominator is not invertible", "[montgomery]") {
  // n = 7 * 13; sigma = 13 gives v = 52 and gcd(52, 91) = 13.
  const mpz_class n(91);
  const auto made = lenstra::suyama(n, mpz_class(13));
  REQUIRE(made.factor.has_value());
  REQUIRE(*made.factor == 13);
}
