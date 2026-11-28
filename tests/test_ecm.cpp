#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>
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
} // namespace

TEST_CASE("ecm_multiplier equals lcm(1..b1)", "[ecm]") {
  for (unsigned long b1 : {2UL, 10UL, 100UL, 10000UL, 100000UL}) {
    mpz_class expected = 1;
    for (unsigned long i = 2; i <= b1; ++i)
      mpz_lcm_ui(expected.get_mpz_t(), expected.get_mpz_t(), i);
    INFO("b1 = " << b1);
    REQUIRE(ecm_multiplier(b1) == expected);
  }
}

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
  std::optional<unsigned> w1, w2;
  const auto d1 = ecm(n, opts(1000, 100, true), a, l1, &w1);
  const auto d2 = ecm(n, opts(1000, 100, true), b, l2, &w2);
  REQUIRE(d1.has_value());
  REQUIRE(d1 == d2);
  REQUIRE(w1 == w2);
  REQUIRE(n % *d1 == 0);
  REQUIRE(*d1 > 1);
  REQUIRE(*d1 < n);
}

TEST_CASE("ecm keeps the same winner with 1, 2 and 4 threads", "[ecm][threads]") {
  const mpz_class n = mpz_class(1000003) * 1000033;
  Options options;
  options.b1 = 1000;
  options.curves = 100;
  options.b2 = 0;
  std::optional<unsigned> baseline;
  mpz_class expected_factor;
  for (unsigned threads : {1u, 2u, 4u}) {
    options.threads = threads;
    Rng rng{mpz_class(99)};
    std::ostringstream log;
    std::optional<unsigned> winner;
    const auto d = ecm(n, options, rng, log, &winner);
    REQUIRE(d.has_value());
    if (threads == 1) {
      baseline = winner;
      expected_factor = *d;
    }
    INFO("threads = " << threads);
    REQUIRE(*d == expected_factor);
    REQUIRE(winner == baseline);
  }
}

TEST_CASE("ecm logs one block per curve only when verbose", "[ecm]") {
  Rng rng(mpz_class(3));
  std::ostringstream quiet, loud;
  (void)ecm(mpz_class(1000003) * 1000033, opts(10, 2, false), rng, quiet);
  REQUIRE(quiet.str().empty());

  Rng rng2(mpz_class(3));
  (void)ecm(1009, opts(10, 2, true), rng2, loud); // prime: no factor, both curves run
  const std::string text = loud.str();
  REQUIRE(text.find("Curve 0. b1=10. Using Montgomery curve sigma=") == 0);
  REQUIRE(text.find("Curve 1. b1=10.") != std::string::npos);
  REQUIRE(text.find(" A24=") != std::string::npos);
}

TEST_CASE("ecm gives up on a prime and on an impossible budget", "[ecm]") {
  Rng rng(mpz_class(1));
  std::ostringstream log;
  REQUIRE_FALSE(ecm(1000003, opts(100, 5), rng, log).has_value());
  // 92-bit composite with b1=2, one curve: the original also fails here.
  REQUIRE_FALSE(ecm(mpz_class("4951760154835678088235319297"), opts(2, 1), rng, log).has_value());
}
