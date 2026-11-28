#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include "lenstra/trial_division.hpp"

using lenstra::trial_division;

TEST_CASE("trial_division: factores pequeños y cofactor", "[trial_division]") {
  auto r = trial_division(15);
  REQUIRE(r.factors.at(mpz_class(3)) == 1);
  REQUIRE(r.factors.at(mpz_class(5)) == 1);
  REQUIRE(r.cofactor == 1);

  r = trial_division(12);
  REQUIRE(r.factors.at(mpz_class(2)) == 2);
  REQUIRE(r.factors.at(mpz_class(3)) == 1);
  REQUIRE(r.cofactor == 1);

  r = trial_division(mpz_class(1009)); // primo pequeño: se extrae, cofactor 1
  REQUIRE(r.factors.at(mpz_class(1009)) == 1);
  REQUIRE(r.cofactor == 1);

  const mpz_class semiprime = mpz_class(1000003) * 1000033;
  r = trial_division(semiprime);
  REQUIRE(r.factors.empty());
  REQUIRE(r.cofactor == semiprime);

  r = trial_division(mpz_class(1000003) * 2);
  REQUIRE(r.factors.at(mpz_class(2)) == 1);
  REQUIRE(r.cofactor == 1000003);
}
