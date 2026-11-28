#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include "lenstra/rho.hpp"
#include "lenstra/rng.hpp"
#include "support.hpp"

using lenstra::pollard_rho;
using lenstra::Rng;

TEST_CASE("pollard_rho: classic semiprime", "[rho]") {
  Rng rng(mpz_class(1));
  const mpz_class n = mpz_class(1000003) * 1000033;
  const auto d = pollard_rho(n, rng);
  REQUIRE(d.has_value());
  REQUIRE((*d == 1000003 || *d == 1000033));
}

TEST_CASE("pollard_rho: even numbers and degenerate input", "[rho]") {
  Rng rng(mpz_class(1));
  REQUIRE(pollard_rho(4, rng) == 2);
  REQUIRE(pollard_rho(1000, rng) == 2);
  REQUIRE_FALSE(pollard_rho(1, rng).has_value());
  REQUIRE_FALSE(pollard_rho(2, rng).has_value());
  REQUIRE_FALSE(pollard_rho(3, rng).has_value());
  REQUIRE_FALSE(pollard_rho(mpz_class(1000003) * 1000033, rng, 0).has_value());
}

TEST_CASE("pollard_rho: never returns a trivial divisor", "[rho]") {
  Rng rng(mpz_class(1));
  for (int n : {9, 25, 49, 15, 21, 91, 121, 169, 10403}) {
    const auto d = pollard_rho(n, rng);
    if (d) {
      INFO("n = " << n);
      REQUIRE(*d > 1);
      REQUIRE(*d < n);
      REQUIRE(n % *d == 0);
    }
  }
}

TEST_CASE("pollard_rho: squares and 32-bit semiprimes", "[rho]") {
  Rng rng(mpz_class(7));
  const mpz_class p(1000003);
  REQUIRE(pollard_rho(p * p, rng) == p);

  const mpz_class q("1000000007"), r("4294967291");
  const auto d = pollard_rho(q * r, rng);
  REQUIRE(d.has_value());
  REQUIRE((*d == q || *d == r));
}

TEST_CASE("pollard_rho: 20-bit-factor semiprimes from the fixtures", "[rho][fixtures]") {
  Rng rng(mpz_class(1));
  int checked = 0;
  for (const auto &row : support::read_tsv("factorization.tsv")) {
    if (row[0] != "semiprime_20b")
      continue;
    const mpz_class n(row[1]);
    const auto d = pollard_rho(n, rng);
    INFO("n = " << n);
    REQUIRE(d.has_value());
    REQUIRE(*d > 1);
    REQUIRE(*d < n);
    REQUIRE(n % *d == 0);
    ++checked;
  }
  REQUIRE(checked == 5);
}
