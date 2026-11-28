#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include "lenstra/trial_division.hpp"
#include "support.hpp"

using lenstra::trial_division;

namespace {

mpz_class product_of(const lenstra::TrialDivisionResult &result) {
  mpz_class product = result.cofactor;
  for (const auto &[p, e] : result.factors) {
    mpz_class pe;
    mpz_pow_ui(pe.get_mpz_t(), p.get_mpz_t(), e);
    product *= pe;
  }
  return product;
}

} // namespace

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

TEST_CASE("trial_division: mismos factores en las fixtures", "[trial_division][fixtures]") {
  for (const auto &row : support::read_tsv("factorization.tsv")) {
    const mpz_class n(row[1]);
    const auto result = trial_division(n);
    INFO("n = " << n);
    REQUIRE(product_of(result) == n);
    mpz_class expected_cofactor = 1;
    for (const auto &[p, e] : support::parse_factors(row[2])) {
      if (p <= 10000) {
        REQUIRE(result.factors.at(p) == e);
      } else {
        mpz_class pe;
        mpz_pow_ui(pe.get_mpz_t(), p.get_mpz_t(), e);
        expected_cofactor *= pe;
      }
    }
    REQUIRE(result.cofactor == expected_cofactor);
  }
}
