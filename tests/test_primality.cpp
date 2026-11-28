#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include "lenstra/primality.hpp"
#include "support.hpp"

using lenstra::is_prime;

namespace {
mpz_class pow2(unsigned e) { return mpz_class(1) << e; }
} // namespace

// Ported from the original test_miller_rabin.py.
TEST_CASE("is_prime: edge cases", "[primality]") {
  REQUIRE_FALSE(is_prime(0));
  REQUIRE_FALSE(is_prime(1));
  REQUIRE_FALSE(is_prime(-7));
  REQUIRE(is_prime(2));
  REQUIRE(is_prime(3));
  for (unsigned e : {2u, 3u, 4u, 5u, 6u})
    REQUIRE_FALSE(is_prime(pow2(e)));
  REQUIRE_FALSE(is_prime(9));
}

TEST_CASE("is_prime: Carmichael numbers", "[primality]") {
  for (int n : {561, 1105, 1729})
    REQUIRE_FALSE(is_prime(n));
}

TEST_CASE("is_prime: known primes and pseudoprimes", "[primality]") {
  REQUIRE(is_prime(pow2(61) - 1));
  REQUIRE_FALSE(is_prime(mpz_class("3215031751"))); // strong pseudoprime to bases 2,3,5,7
}

TEST_CASE("is_prime: n above 2^64", "[primality]") {
  REQUIRE(is_prime(pow2(127) - 1, 40));
  REQUIRE_FALSE(is_prime((pow2(61) - 1) * (pow2(31) - 1), 40));
}

TEST_CASE("is_prime: rounds does not overflow", "[primality]") {
  REQUIRE(is_prime(pow2(127) - 1, 0));
  // 24 + rounds would not fit in int; a composite is rejected by BPSW before any
  // extra round runs (a prime would really run ~2^31 rounds, so it is not tested).
  REQUIRE_FALSE(is_prime(pow2(127) + 1, 4294967295u));
}

TEST_CASE("is_prime: all primality fixtures agree", "[primality][fixtures]") {
  const auto rows = support::read_tsv("primality.tsv");
  REQUIRE(rows.size() >= 500);
  for (const auto &r : rows) {
    const mpz_class n(r[1]);
    INFO(r[0] << " n = " << n);
    REQUIRE(is_prime(n, 40) == (r[2] == "1"));
  }
}
