#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <random>
#include <sstream>

#include "lenstra/factor.hpp"
#include "lenstra/rng.hpp"

using namespace lenstra;

TEST_CASE("10000 structured integers factorize into primes whose product is n", "[property]") {
  constexpr std::array<unsigned long, 30> kPrimes = {2,  3,  5,  7,  11, 13,  17,  19,  23,  29,
                                                     31, 37, 41, 43, 47, 53,  59,  61,  67,  71,
                                                     73, 79, 83, 89, 97, 101, 103, 107, 109, 113};
  std::mt19937_64 generator(20261128);
  std::uniform_int_distribution<std::size_t> pick(0, kPrimes.size() - 1);
  std::uniform_int_distribution<int> count(1, 5);
  std::uniform_int_distribution<int> exponent(1, 4);

  Options options;
  options.auto_params = false;
  options.threads = 1;
  options.b2 = 0;
  options.b1 = 1000;
  options.curves = 1;

  for (int iteration = 0; iteration < 10000; ++iteration) {
    mpz_class n = 1;
    const int terms = count(generator);
    for (int term = 0; term < terms; ++term) {
      mpz_class prime(kPrimes[pick(generator)]);
      mpz_class power;
      mpz_pow_ui(power.get_mpz_t(), prime.get_mpz_t(), exponent(generator));
      n *= power;
    }
    if (n == 1)
      n = 2;

    Rng rng{mpz_class(iteration + 1)};
    std::ostringstream log;
    const auto result = factorize(n, options, rng, log);
    INFO("n = " << n);
    REQUIRE(result.complete());

    mpz_class product = 1;
    for (const auto &[prime, e] : result.primes) {
      REQUIRE(mpz_probab_prime_p(prime.get_mpz_t(), 25) != 0);
      mpz_class power;
      mpz_pow_ui(power.get_mpz_t(), prime.get_mpz_t(), e);
      product *= power;
    }
    REQUIRE(product == n);
  }
}
