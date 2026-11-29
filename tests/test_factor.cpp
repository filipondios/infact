#include <catch2/catch_test_macros.hpp>

#include <gmpxx.h>

#include <sstream>
#include <stdexcept>

#include "lenstra/factor.hpp"
#include "lenstra/perfect_power.hpp"
#include "lenstra/rng.hpp"

using namespace lenstra;

namespace {

Options small_budget() {
  Options o;
  o.b1 = 2;
  o.curves = 1;
  o.auto_params = false;
  return o;
}

mpz_class product_of(const Result &result) {
  mpz_class product = 1;
  for (const auto &[p, e] : result.primes) {
    mpz_class pe;
    mpz_pow_ui(pe.get_mpz_t(), p.get_mpz_t(), e);
    product *= pe;
  }
  for (const auto &composite : result.unfactored)
    product *= composite;
  return product;
}

} // namespace

TEST_CASE("perfect_power_root finds the exact prime exponent",
          "[perfect_power]") {
  const mpz_class p("10000000000000000000000013");
  REQUIRE(perfect_power_root(p * p) == p);
  REQUIRE(perfect_power_root(mpz_class(1) << 100) == mpz_class(1) << 50);
  REQUIRE_FALSE(perfect_power_root(mpz_class(15)).has_value());
  REQUIRE_FALSE(perfect_power_root(mpz_class(1)).has_value());
}

TEST_CASE("factorize handles perfect powers", "[factor][perfect_power]") {
  Options options;
  Rng rng(mpz_class(1));
  std::ostringstream log;

  const mpz_class big("10000000000000000000000013");
  auto result = factorize(big * big, options, rng, log);
  REQUIRE(result.complete());
  REQUIRE(result.primes.size() == 1);
  REQUIRE(result.primes.at(big) == 2);

  for (unsigned exponent : {3u, 7u}) {
    const mpz_class p(1000003);
    mpz_class n;
    mpz_pow_ui(n.get_mpz_t(), p.get_mpz_t(), exponent);
    result = factorize(n, options, rng, log);
    REQUIRE(result.complete());
    REQUIRE(result.primes.at(p) == exponent);
  }

  const mpz_class p(1000003), q(1000033);
  result = factorize((p * q) * (p * q), options, rng, log);
  REQUIRE(result.complete());
  REQUIRE(result.primes.at(p) == 2);
  REQUIRE(result.primes.at(q) == 2);

  result = factorize(mpz_class(1) << 100, options, rng, log);
  REQUIRE(result.complete());
  REQUIRE(result.primes.at(mpz_class(2)) == 100);
}

TEST_CASE("factorize contract for invalid input", "[factor]") {
  Options options;
  Rng rng(mpz_class(1));
  std::ostringstream log;
  REQUIRE_THROWS_AS(factorize(mpz_class(-15), options, rng, log),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(factorize(mpz_class(0), options, rng, log),
                    std::invalid_argument);

  const auto one = factorize(mpz_class(1), options, rng, log);
  REQUIRE(one.complete());
  REQUIRE(one.primes.empty());
  const auto two = factorize(mpz_class(2), options, rng, log);
  REQUIRE(two.complete());
  REQUIRE(two.primes.at(mpz_class(2)) == 1);
}

TEST_CASE("factorize keeps partial results when a branch fails", "[factor]") {
  Rng rng(mpz_class(1));
  std::ostringstream log;
  const mpz_class n("464240687941700915234889");
  const auto result = factorize(n, small_budget(), rng, log);
  REQUIRE_FALSE(result.complete());
  REQUIRE(result.primes.at(mpz_class(3)) == 1);
  REQUIRE_FALSE(result.unfactored.empty());
  REQUIRE(product_of(result) == n);
}

TEST_CASE("auto-scaling finds the 17-digit factor of 2^128+1",
          "[factor][auto]") {
  const mpz_class n("340282366920938463463374607431768211457");
  Options options;
  options.b2 = 0; // stage 1 only keeps the test short; defaults also work
  for (long seed : {1L, 2L}) {
    Rng rng{mpz_class(seed)};
    std::ostringstream log;
    const auto result = factorize(n, options, rng, log);
    INFO("seed = " << seed);
    REQUIRE(result.complete());
    REQUIRE(result.primes.size() == 2);
    REQUIRE(result.origins.at(mpz_class("59649589127497217")).b1 == 11000);
  }
}

TEST_CASE("small factors do not pay higher levels", "[factor][auto]") {
  Options options;
  Rng rng{mpz_class(1)};
  std::ostringstream log;
  const mpz_class n = mpz_class(3) * mpz_class(1000003) * mpz_class(1000033);
  const auto result = factorize(n, options, rng, log);
  REQUIRE(result.complete());
  REQUIRE(result.origins.at(mpz_class(3)).method == Method::TrialDivision);
  REQUIRE(product_of(result) == n);
}

TEST_CASE("max_level bounds the auto-scaling effort", "[factor][auto]") {
  Options options;
  options.max_level = 1;
  options.b2 = 0;
  Rng rng{mpz_class(1)};
  std::ostringstream log;
  const auto result = factorize(
      mpz_class("340282366920938463463374607431768211457"), options, rng, log);
  REQUIRE_FALSE(result.complete());
}

TEST_CASE("perfect powers are detected in cofactors created at higher levels",
          "[factor][auto][perfect_power]") {
  // p * q^2 with q = 10^24 + 12369 prime. The square only appears once ECM has
  // split p off at a level above the first, so it must be checked there too.
  const mpz_class p("10000000000000793");
  const mpz_class q("1000000000000000000012369");
  const mpz_class n = p * q * q;
  Options options;
  options.max_level = 3;
  Rng rng{mpz_class(1)};
  std::ostringstream log;
  const auto result = factorize(n, options, rng, log);
  REQUIRE(result.complete());
  REQUIRE(result.primes.size() == 2);
  REQUIRE(result.primes.at(p) == 1);
  REQUIRE(result.primes.at(q) == 2);
  REQUIRE(product_of(result) == n);
}

TEST_CASE("a repeated irreducible composite keeps its multiplicity",
          "[factor][perfect_power]") {
  // n = c^2 with c = 154746895980566971744963, a composite that b1=2 cannot
  // split.
  const mpz_class n("23946601815620414395683098356857066389115871369");
  Rng rng{mpz_class(1)};
  std::ostringstream log;
  Result result;
  REQUIRE_NOTHROW(result = factorize(n, small_budget(), rng, log));
  REQUIRE_FALSE(result.complete());
  REQUIRE(product_of(result) == n);
  // Both copies of the square root are reported.
  REQUIRE(result.unfactored.size() == 2);
  REQUIRE(result.unfactored[0] == result.unfactored[1]);
  REQUIRE(result.unfactored[0] * result.unfactored[1] == n);
}
