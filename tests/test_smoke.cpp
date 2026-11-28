// Skeleton checks (T0.1/T0.2): toolchain, GMP C++ bindings, public types, Rng.
#include <catch2/catch_test_macros.hpp>

#include <gmpxx.h>

#include <string>

#include "lenstra/factor.hpp"
#include "lenstra/rng.hpp"

TEST_CASE("GMP C++ bindings work and are 6.3.x", "[smoke]") {
  mpz_class a("123456789012345678901234567890");
  mpz_class b = a * a + 1;
  REQUIRE(b % a == 1);
  REQUIRE(std::string(gmp_version).rfind("6.3", 0) == 0);
}

TEST_CASE("Options defaults match the Python CLI", "[smoke]") {
  const lenstra::Options o;
  REQUIRE(o.b1 == 10000);
  REQUIRE(o.curves == 100);
  REQUIRE(o.rounds == 40);
  REQUIRE_FALSE(o.verbose);
}

TEST_CASE("Result::complete reflects unfactored cofactors", "[smoke]") {
  lenstra::Result r;
  REQUIRE(r.complete());
  r.unfactored.push_back(mpz_class(15));
  REQUIRE_FALSE(r.complete());
}

TEST_CASE("Rng is reproducible for a fixed seed", "[smoke][rng]") {
  lenstra::Rng a(mpz_class(7)), b(mpz_class(7)), c(mpz_class(8));
  const mpz_class bound("1000000000000000000000000");
  bool differs = false;
  for (int i = 0; i < 20; ++i) {
    const mpz_class x = a.below(bound), y = b.below(bound), z = c.below(bound);
    REQUIRE(x == y);
    REQUIRE(x < bound);
    differs = differs || x != z;
  }
  REQUIRE(differs);
  for (int i = 0; i < 100; ++i) {
    const mpz_class v = a.between(5, 9);
    REQUIRE(v >= 5);
    REQUIRE(v <= 9);
  }
}
