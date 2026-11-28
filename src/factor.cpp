#include "lenstra/factor.hpp"

#include <optional>
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "lenstra/ecm.hpp"
#include "lenstra/perfect_power.hpp"
#include "lenstra/primality.hpp"
#include "lenstra/rho.hpp"
#include "lenstra/trial_division.hpp"

namespace lenstra {
namespace {

struct Work {
  mpz_class value;
  unsigned power = 1;
};

bool valid_divisor(const mpz_class &d, const mpz_class &n) { return d > 1 && d < n && n % d == 0; }

} // namespace

Result factorize(const mpz_class &n, const Options &options, Rng &rng, std::ostream &log) {
  if (n < 1)
    throw std::invalid_argument("factorize: n must be >= 1");

  Result result;
  if (n == 1)
    return result;

  std::vector<Work> pending{{n, 1}};
  while (!pending.empty()) {
    const Work current = std::move(pending.back());
    pending.pop_back();
    if (current.value == 1)
      continue;
    const mpz_class &value = current.value;

    if (is_prime(value, options.rounds)) {
      result.primes[value] += current.power;
      continue;
    }

    const auto small = trial_division(value);
    if (!small.factors.empty()) {
      for (const auto &[p, e] : small.factors)
        result.primes[p] += current.power * e;
      if (options.verbose)
        log << "Found " << small.factors.size() << " small factor(s) by trial division\n";
      if (small.cofactor > 1)
        pending.push_back({small.cofactor, current.power});
      continue;
    }

    if (const auto root = perfect_power_root(value); root && valid_divisor(*root, value)) {
      mpz_class exact_root;
      const auto exponent =
          mpz_remove(exact_root.get_mpz_t(), value.get_mpz_t(), root->get_mpz_t());
      pending.push_back({*root, current.power * static_cast<unsigned>(exponent)});
      continue;
    }
    std::optional<mpz_class> d = pollard_rho(value, rng);
    const char *method = "Pollard rho";
    if (!d) {
      d = ecm(value, options, rng, log);
      method = "ECM";
    }
    if (!d || !valid_divisor(*d, value)) {
      result.unfactored.push_back(value);
      continue;
    }
    if (options.verbose)
      log << "Found factor " << *d << " by " << method << '\n';

    pending.push_back({*d, current.power});
    pending.push_back({value / *d, current.power});
  }

  mpz_class product = 1;
  for (const auto &[p, e] : result.primes) {
    mpz_class pe;
    mpz_pow_ui(pe.get_mpz_t(), p.get_mpz_t(), e);
    product *= pe;
  }
  for (const auto &composite : result.unfactored)
    product *= composite;
  if (product != n)
    throw std::logic_error("factorize: product of factors != n");
  return result;
}

} // namespace lenstra
