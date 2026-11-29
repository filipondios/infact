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

AffinePoint add_affine(const AffinePoint &p, const AffinePoint &q,
                       const mpz_class &a, const mpz_class &modulus) {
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

AffinePoint mul_affine(AffinePoint p, mpz_class k, const mpz_class &a,
                       const mpz_class &modulus) {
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

TEST_CASE("Montgomery XZ ladder agrees with the affine reference",
          "[montgomery]") {
  const std::pair<long, long> cases[] = {
      {101, 6}, {103, 6}, {1009, 12}, {10007, 9}};
  for (const auto &[prime, sigma] : cases) {
    const mpz_class p(prime);
    const auto made = lenstra::suyama(p, mpz_class(sigma));
    REQUIRE(made.params.has_value());
    REQUIRE_FALSE(made.factor.has_value());
    const auto &params = *made.params;

    const mpz_class a = reduced(4 * params.a24 - 2, p);
    const mpz_class base_x = reduced(params.x * inverse(params.z, p), p);
    const mpz_class rhs =
        reduced(base_x * base_x * base_x + a * base_x * base_x + base_x, p);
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
      const auto expected =
          mul_affine({base_x, base_y, false}, mpz_class(k), a, p);
      INFO("p = " << p << ", k = " << k);
      REQUIRE(got == expected.x);
    }
  }
}

TEST_CASE("gcd == n recovery returns a factor on a fixed seed",
          "[montgomery][ecm]") {
  // 1001 = 7 * 11 * 13, seed 1: without replaying the block the gcd is all of
  // n.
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

TEST_CASE("Suyama reports a factor when the denominator is not invertible",
          "[montgomery]") {
  // n = 7 * 13; sigma = 13 gives v = 52 and gcd(52, 91) = 13.
  const mpz_class n(91);
  const auto made = lenstra::suyama(n, mpz_class(13));
  REQUIRE(made.factor.has_value());
  REQUIRE(*made.factor == 13);
}

TEST_CASE(
    "stage 2 finds the factor on a large share of the curves stage 1 misses",
    "[montgomery][ecm][stage2]") {
  // p ~ 10^12, q ~ 10^42, B1 = 2000. A stage 2 that walks wrong points finds
  // nothing (0 of 600); a correct one finds well over 90.
  mpz_class p, q;
  mpz_nextprime(p.get_mpz_t(), mpz_class("1000000000000").get_mpz_t());
  mpz_nextprime(
      q.get_mpz_t(),
      mpz_class("1000000000000000000000000000000000000000000").get_mpz_t());
  const mpz_class n = p * q;
  constexpr unsigned long b1 = 2000, b2 = 100 * b1;
  const mpz_class k = lenstra::ecm_multiplier(b1);

  int missed_by_stage1 = 0, found_by_stage2 = 0;
  for (int i = 0; i < 600; ++i) {
    const auto made = lenstra::suyama(n, mpz_class(1000 + 31 * i));
    if (made.factor || !made.params)
      continue;
    const auto ladder = lenstra::montgomery_ladder(n, *made.params, k);
    if (ladder.factor)
      continue; // stage 1 already succeeded on this curve
    ++missed_by_stage1;
    const auto factor = lenstra::ecm_stage2(n, *made.params, ladder, b1, b2);
    if (factor) {
      REQUIRE(*factor > 1);
      REQUIRE(*factor < n);
      REQUIRE(n % *factor == 0);
      ++found_by_stage2;
    }
  }
  INFO("curves missed by stage 1: " << missed_by_stage1);
  REQUIRE(found_by_stage2 >= 90);
}

namespace {

// Independent oracle: does some prime l in (b1, b2] satisfy l * Q = O modulo
// the prime p?
bool order_hits_a_prime_in_window(const mpz_class &p,
                                  const lenstra::SuyamaParams &params,
                                  const lenstra::LadderResult &stage1,
                                  unsigned long b1, unsigned long b2) {
  const mpz_class qx = reduced(stage1.x, p), qz = reduced(stage1.z, p);
  if (qz == 0)
    return false; // stage 1 already caught it
  const lenstra::SuyamaParams mod_p{reduced(params.x, p), reduced(params.z, p),
                                    reduced(params.a24, p)};
  mpz_class l(static_cast<unsigned long>(b1));
  for (;;) {
    mpz_nextprime(l.get_mpz_t(), l.get_mpz_t());
    if (l > b2)
      return false;
    if (lenstra::montgomery_ladder_from(p, mod_p, qx, qz, l).z == 0)
      return true;
  }
}

} // namespace

TEST_CASE("stage 2 covers every prime between b1 and b2 including the stretch "
          "just above b1",
          "[montgomery][stage2]") {
  struct Case {
    unsigned long p_start, b1, b2;
    int curves;
  };
  mpz_class q;
  mpz_nextprime(q.get_mpz_t(),
                mpz_class("1000000000000000000000000000000").get_mpz_t());

  int oracle_hits = 0;
  // b2 = 10 * b1 on purpose: a prime l > b1 then has no multiple t*l <= b2 with
  // t coprime to 210 other than l itself, so only a window that really contains
  // l can find it. With p ~ 5000 and b1 = 120 many orders end in a prime inside
  // the first window (120, 315).
  for (const Case c :
       {Case{5000, 120, 1200, 600}, Case{1000000, 2000, 20000, 300}}) {
    mpz_class p;
    mpz_nextprime(p.get_mpz_t(), mpz_class(c.p_start).get_mpz_t());
    const mpz_class n = p * q;
    const mpz_class k = lenstra::ecm_multiplier(c.b1);
    for (int sigma = 6; sigma < 6 + c.curves; ++sigma) {
      const auto made = lenstra::suyama(n, mpz_class(sigma));
      if (!made.params)
        continue;
      const auto stage1 = lenstra::montgomery_ladder(n, *made.params, k);
      if (stage1.factor)
        continue;
      // The oracle works modulo p alone; stage 1 on n reduces to the same point
      // mod p.
      if (!order_hits_a_prime_in_window(p, *made.params, stage1, c.b1, c.b2))
        continue;
      ++oracle_hits;
      const auto factor =
          lenstra::ecm_stage2(n, *made.params, stage1, c.b1, c.b2);
      INFO("p = " << p << ", b1 = " << c.b1 << ", sigma = " << sigma);
      REQUIRE(factor.has_value());
      REQUIRE(*factor == p);
    }
  }
  REQUIRE(oracle_hits >= 20); // the loop is not vacuous
}
