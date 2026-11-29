#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <random>
#include <sstream>

#include "lenstra/factor.hpp"
#include "lenstra/rng.hpp"

using namespace lenstra;

TEST_CASE("10000 structured integers factorize into primes whose product is n",
          "[property]") {
  constexpr std::array<unsigned long, 30> kPrimes = {
      2,  3,  5,  7,  11, 13, 17, 19, 23, 29, 31,  37,  41,  43,  47,
      53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113};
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

namespace {

// Random prime with exactly `bits` bits.
mpz_class random_prime(std::mt19937_64 &generator, int bits) {
  mpz_class candidate = mpz_class(1) << static_cast<unsigned long>(bits - 1);
  for (int bit = 0; bit < bits - 1; ++bit)
    if (generator() & 1)
      candidate += mpz_class(1) << static_cast<unsigned long>(bit);
  mpz_class prime;
  mpz_nextprime(prime.get_mpz_t(), candidate.get_mpz_t());
  return prime;
}

// factorize() must account for every factor of n, whatever it managed to split.
void require_consistent(const mpz_class &n, const Result &result) {
  mpz_class product = 1;
  for (const auto &[prime, e] : result.primes) {
    REQUIRE(mpz_probab_prime_p(prime.get_mpz_t(), 25) != 0);
    mpz_class power;
    mpz_pow_ui(power.get_mpz_t(), prime.get_mpz_t(), e);
    product *= power;
  }
  for (const auto &composite : result.unfactored) {
    REQUIRE(mpz_probab_prime_p(composite.get_mpz_t(), 25) == 0);
    product *= composite;
  }
  REQUIRE(product == n);
}

} // namespace

// These cases need ECM, perfect powers at higher levels and repeated cofactors,
// which the small-prime test above never reaches (everything there falls to
// trial division).
TEST_CASE("automatic mode factorizes products of 14-40 bit primes with "
          "exponents up to 5",
          "[property]") {
  std::mt19937_64 generator(20261129);
  std::uniform_int_distribution<int> bits(14, 40);
  std::uniform_int_distribution<int> count(1, 3);
  std::uniform_int_distribution<unsigned> exponent(1, 5);

  Options options; // auto_params = true: the levels of the real program
  options.threads = 1;

  for (int iteration = 0; iteration < 60; ++iteration) {
    mpz_class n = 1;
    for (int term = 0, terms = count(generator); term < terms; ++term) {
      mpz_class power;
      mpz_pow_ui(power.get_mpz_t(),
                 random_prime(generator, bits(generator)).get_mpz_t(),
                 exponent(generator));
      n *= power;
    }
    if (n == 1)
      n = 2;

    Rng rng{mpz_class(iteration + 1)};
    std::ostringstream log;
    const auto result = factorize(n, options, rng, log);
    INFO("n = " << n);
    REQUIRE(result.complete());
    require_consistent(n, result);
  }
}

TEST_CASE("incomplete runs keep the product invariant, with repeated composite "
          "cofactors",
          "[property]") {
  std::mt19937_64 generator(20261130);
  Options options;
  options.auto_params = false;
  options.threads = 1;
  options.b1 = 2; // too small for 30-40 bit factors: forces incomplete results
  options.b2 = 0;
  options.curves = 1;

  for (int iteration = 0; iteration < 40; ++iteration) {
    const mpz_class composite = random_prime(generator, 30 + iteration % 11) *
                                random_prime(generator, 40);
    mpz_class n = composite;
    if (iteration % 2 == 1)
      n *= composite; // c^2: an irreducible composite that repeats
    Rng rng{mpz_class(iteration + 1)};
    std::ostringstream log;
    INFO("n = " << n);
    const auto result =
        factorize(n, options, rng, log); // throws if the product is wrong
    require_consistent(n, result);
  }
}
