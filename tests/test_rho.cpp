#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include "lenstra/rho.hpp"
#include "support.hpp"

using lenstra::pollard_rho;

TEST_CASE("pollard_rho: classic semiprime", "[rho]") {
  const mpz_class n = mpz_class(1000003) * 1000033;
  const auto d = pollard_rho(n);
  REQUIRE(d.has_value());
  REQUIRE((*d == 1000003 || *d == 1000033));
}

TEST_CASE("pollard_rho: even numbers and degenerate input", "[rho]") {
  REQUIRE(pollard_rho(4) == 2);
  REQUIRE(pollard_rho(1000) == 2);
  REQUIRE_FALSE(pollard_rho(1).has_value());
  REQUIRE_FALSE(pollard_rho(2).has_value());
  REQUIRE_FALSE(pollard_rho(3).has_value());
}

TEST_CASE("pollard_rho: never returns a trivial divisor", "[rho]") {
  for (int n : {9, 25, 49, 15, 21, 91, 121, 169, 10403}) {
    const auto d = pollard_rho(n);
    if (d) {
      INFO("n = " << n);
      REQUIRE(*d > 1);
      REQUIRE(*d < n);
      REQUIRE(n % *d == 0);
    }
  }
}

TEST_CASE("pollard_rho: 20-bit-factor semiprimes from the fixtures", "[rho][fixtures]") {
  int checked = 0;
  for (const auto &r : support::read_tsv("factorization.tsv")) {
    if (r[0] != "semiprime_20b")
      continue;
    const mpz_class n(r[1]);
    const auto d = pollard_rho(n);
    INFO("n = " << n);
    REQUIRE(d.has_value());
    REQUIRE(*d > 1);
    REQUIRE(*d < n);
    REQUIRE(n % *d == 0);
    ++checked;
  }
  REQUIRE(checked == 5);
}
