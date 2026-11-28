#include <catch2/catch_test_macros.hpp>

#include <gmpxx.h>

#include <sstream>

#include "lenstra/ecm.hpp"

using namespace lenstra;

namespace {
Options opts(unsigned long b1, unsigned curves, bool verbose = false) {
  Options o;
  o.b1 = b1;
  o.curves = curves;
  o.verbose = verbose;
  return o;
}
}  // namespace

TEST_CASE("ecm finds a divisor of 15", "[ecm]") {
  Rng rng(mpz_class(0));
  std::ostringstream log;
  const auto d = ecm(15, opts(10, 100), rng, log);
  REQUIRE(d.has_value());
  REQUIRE((*d == 3 || *d == 5));
}

TEST_CASE("ecm is reproducible for a fixed seed", "[ecm]") {
  const mpz_class n = mpz_class(1000003) * 1000033;
  std::ostringstream l1, l2;
  Rng a(mpz_class(99)), b(mpz_class(99));
  const auto d1 = ecm(n, opts(1000, 100, true), a, l1);
  const auto d2 = ecm(n, opts(1000, 100, true), b, l2);
  REQUIRE(d1.has_value());
  REQUIRE(d1 == d2);
  REQUIRE(l1.str() == l2.str());
  REQUIRE(n % *d1 == 0);
  REQUIRE(*d1 > 1);
  REQUIRE(*d1 < n);
}

TEST_CASE("ecm logs one block per curve only when verbose", "[ecm]") {
  Rng rng(mpz_class(3));
  std::ostringstream quiet, loud;
  (void)ecm(mpz_class(1000003) * 1000033, opts(10, 2, false), rng, quiet);
  REQUIRE(quiet.str().empty());

  Rng rng2(mpz_class(3));
  (void)ecm(1009, opts(10, 2, true), rng2, loud);  // prime: no factor, both curves run
  const std::string text = loud.str();
  REQUIRE(text.find("Curve 0. b1=10. Using curve y^2 = x^3 + ax + b where\na = 0x") == 0);
  REQUIRE(text.find("Curve 1. b1=10.") != std::string::npos);
  REQUIRE(text.find("initial point = (0x") != std::string::npos);
}

TEST_CASE("ecm gives up on a prime and on an impossible budget", "[ecm]") {
  Rng rng(mpz_class(1));
  std::ostringstream log;
  REQUIRE_FALSE(ecm(1000003, opts(100, 5), rng, log).has_value());
  // 92-bit composite with b1=2, one curve: the original also fails here.
  REQUIRE_FALSE(ecm(mpz_class("4951760154835678088235319297"), opts(2, 1), rng, log).has_value());
}
