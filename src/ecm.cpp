#include "lenstra/ecm.hpp"

#include <cstddef>
#include <ostream>
#include <utility>
#include <vector>

#include "lenstra/montgomery.hpp"

namespace lenstra {
namespace {

std::vector<unsigned long> primes_up_to(unsigned long limit) {
  std::vector<bool> composite(limit + 1, false);
  std::vector<unsigned long> primes;
  for (unsigned long i = 2; i <= limit; ++i) {
    if (composite[i])
      continue;
    primes.push_back(i);
    if (i <= limit / i)
      for (unsigned long j = i * i; j <= limit; j += i)
        composite[j] = true;
  }
  return primes;
}

} // namespace

mpz_class ecm_multiplier(unsigned long b1) {
  std::vector<mpz_class> factors;
  for (unsigned long p : primes_up_to(b1)) {
    unsigned long power = p;
    while (power <= b1 / p)
      power *= p;
    factors.emplace_back(power);
  }
  // Pairwise product tree: linear work instead of one big multiplication per prime.
  while (factors.size() > 1) {
    std::vector<mpz_class> next;
    next.reserve((factors.size() + 1) / 2);
    for (std::size_t i = 0; i + 1 < factors.size(); i += 2)
      next.push_back(factors[i] * factors[i + 1]);
    if (factors.size() % 2 != 0)
      next.push_back(std::move(factors.back()));
    factors = std::move(next);
  }
  return factors.empty() ? mpz_class(1) : factors.front();
}

std::optional<mpz_class> ecm(const mpz_class &n, const Options &options, Rng &rng,
                             std::ostream &log) {
  const mpz_class k = ecm_multiplier(options.b1);
  const unsigned long b2 = options.b2.value_or(100UL * options.b1);

  for (unsigned i = 0; i < options.curves; ++i) {
    const mpz_class hi = n > 7 ? mpz_class(n - 1) : mpz_class(6);
    const mpz_class sigma = rng.between(6, hi);
    const auto params = suyama(n, sigma);
    if (params.factor)
      return params.factor;
    if (!params.params)
      continue;
    if (options.verbose) {
      log << "Curve " << i << ". b1=" << options.b1 << ". Using Montgomery curve sigma=" << sigma
          << " A24=" << params.params->a24 << '\n';
    }
    const auto ladder = montgomery_ladder(n, *params.params, k);
    if (ladder.factor)
      return ladder.factor;
    mpz_class g;
    mpz_gcd(g.get_mpz_t(), ladder.z.get_mpz_t(), n.get_mpz_t());
    if (g > 1 && g < n)
      return g;
    if (b2 > options.b1) {
      if (const auto stage2 = ecm_stage2(n, *params.params, ladder, options.b1, b2))
        return stage2;
    }
  }
  return std::nullopt;
}

} // namespace lenstra
