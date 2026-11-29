#include "lenstra/trial_division.hpp"

#include <array>
#include <cstddef>
#include <utility>

namespace lenstra {
namespace {

constexpr std::size_t kPrimeLimit = 10000;
constexpr std::size_t kPrimeCount = 1229;

constexpr std::array<unsigned, kPrimeCount> make_small_primes() {
  std::array<bool, kPrimeLimit + 1> composite{};
  std::array<unsigned, kPrimeCount> primes{};
  std::size_t count = 0;

  for (unsigned i = 2; i <= kPrimeLimit; ++i) {
    if (composite[i])
      continue;
    primes[count++] = i;
    if (i <= kPrimeLimit / i)
      for (unsigned j = i * i; j <= kPrimeLimit; j += i)
        composite[j] = true;
  }
  return primes;
}

constexpr auto kSmallPrimes = make_small_primes();
static_assert(kSmallPrimes.back() == 9973);

const mpz_class &small_primorial() {
  static const mpz_class value = [] {
    mpz_class product = 1;

    for (unsigned prime : kSmallPrimes)
      mpz_mul_ui(product.get_mpz_t(), product.get_mpz_t(), prime);
    return product;
  }();
  return value;
}

} // namespace

TrialDivisionResult trial_division(const mpz_class &n) {
  TrialDivisionResult out;
  if (n < 2) {
    out.cofactor = n;
    return out;
  }

  mpz_class shared;
  mpz_gcd(shared.get_mpz_t(), n.get_mpz_t(), small_primorial().get_mpz_t());
  if (shared == 1) {
    out.cofactor = n;
    return out;
  }

  mpz_class remaining = n;
  for (unsigned p : kSmallPrimes) {
    if (remaining < p)
      break;
    if (mpz_divisible_ui_p(remaining.get_mpz_t(), p) == 0)
      continue;

    const mpz_class prime(p);
    mpz_class stripped;
    const auto exponent = mpz_remove(stripped.get_mpz_t(),
                                     remaining.get_mpz_t(), prime.get_mpz_t());
    out.factors.emplace(prime, static_cast<unsigned>(exponent));
    remaining = std::move(stripped);
  }
  out.cofactor = std::move(remaining);
  return out;
}

} // namespace lenstra
