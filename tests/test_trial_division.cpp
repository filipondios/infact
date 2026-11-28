#include <catch2/catch_test_macros.hpp>

#include <gmpxx.h>

#include "lenstra/trial_division.hpp"
#include "support.hpp"

using lenstra::trial_division;

TEST_CASE("trial_division: small cases", "[trial_division]") {
  REQUIRE(trial_division(15) == 3);
  REQUIRE(trial_division(4) == 2);
  REQUIRE(trial_division(1000) == 2);
  REQUIRE(trial_division(1002001) == 7);  // 1001^2
  REQUIRE_FALSE(trial_division(2).has_value());
  REQUIRE_FALSE(trial_division(3).has_value());
  REQUIRE_FALSE(trial_division(1).has_value());
  REQUIRE_FALSE(trial_division(997).has_value());   // prime <= 1000
  REQUIRE_FALSE(trial_division(1009).has_value());  // prime > 1000
}

TEST_CASE("trial_division: divisors above 1000 are not searched", "[trial_division]") {
  REQUIRE_FALSE(trial_division(mpz_class(1000003) * 1000033).has_value());
  REQUIRE(trial_division(mpz_class(1000003) * 2) == 2);
}

TEST_CASE("trial_division: smallest factor on all fixtures", "[trial_division][fixtures]") {
  for (const auto& r : support::read_tsv("factorization.tsv")) {
    const mpz_class n(r[1]);
    const mpz_class smallest = support::parse_factors(r[2]).front().first;
    const auto d = trial_division(n);
    INFO("n = " << n);
    if (smallest < n && smallest <= 1000) {
      REQUIRE(d.has_value());
      REQUIRE(*d == smallest);
    } else {
      REQUIRE_FALSE(d.has_value());
    }
  }
}
