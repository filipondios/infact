#include "lenstra/factor.hpp"

#include <algorithm>
#include <iterator>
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

struct Level {
  unsigned long b1;
  unsigned long b2;
  unsigned curves;
};

// Approximate GMP-ECM levels, calibrated for this implementation's stage 2.
constexpr Level kLevels[] = {{2000, 200000, 30},
                             {11000, 1100000, 100},
                             {50000, 5000000, 300},
                             {250000, 25000000, 700},
                             {1000000, 100000000, 1800}};

bool valid_divisor(const mpz_class &d, const mpz_class &n) { return d > 1 && d < n && n % d == 0; }

} // namespace

Result factorize(const mpz_class &n, const Options &options, Rng &rng, std::ostream &log) {
  if (n < 1)
    throw std::invalid_argument("factorize: n must be >= 1");

  Result result;
  if (n == 1)
    return result;

  std::vector<Work> pending{{n, 1}};
  auto note = [&](const mpz_class &prime, const Options &o) {
    if (options.auto_params)
      result.bounds[prime] = {o.b1, o.b2.value_or(100UL * o.b1)};
  };

  auto process = [&](const Options &o, bool prelude, std::vector<Work> &next) {
    while (!pending.empty()) {
      const Work current = std::move(pending.back());
      pending.pop_back();
      if (current.value == 1)
        continue;
      const mpz_class &value = current.value;

      if (is_prime(value, options.rounds)) {
        result.primes[value] += current.power;
        note(value, o);
        continue;
      }

      if (prelude) {
        const auto small = trial_division(value);
        if (!small.factors.empty()) {
          for (const auto &[p, e] : small.factors) {
            result.primes[p] += current.power * e;
            note(p, o);
          }
          if (options.verbose)
            log << "Found " << small.factors.size() << " small factor(s) by trial division\n";
          if (small.cofactor > 1)
            pending.push_back({small.cofactor, current.power});
          continue;
        }
      }

      if (const auto root = perfect_power_root(value); root && valid_divisor(*root, value)) {
        mpz_class exact_root;
        const auto exponent =
            mpz_remove(exact_root.get_mpz_t(), value.get_mpz_t(), root->get_mpz_t());
        pending.push_back({*root, current.power * static_cast<unsigned>(exponent)});
        continue;
      }

      if (prelude) {
        if (const auto rho = pollard_rho(value, rng); rho && valid_divisor(*rho, value)) {
          if (options.verbose)
            log << "Found factor " << *rho << " by Pollard rho\n";
          pending.push_back({*rho, current.power});
          pending.push_back({value / *rho, current.power});
          continue;
        }
      }

      const auto d = ecm(value, o, rng, log);
      if (!d || !valid_divisor(*d, value)) {
        next.push_back(current);
        continue;
      }
      if (options.verbose)
        log << "Found factor " << *d << " by ECM\n";
      pending.push_back({*d, current.power});
      pending.push_back({value / *d, current.power});
    }
  };

  if (options.auto_params) {
    const unsigned levels = std::min(options.max_level, static_cast<unsigned>(std::size(kLevels)));
    for (unsigned i = 0; i < levels && !pending.empty(); ++i) {
      Options level_options = options;
      level_options.b1 = kLevels[i].b1;
      if (!level_options.b2)
        level_options.b2 = kLevels[i].b2;
      level_options.curves = kLevels[i].curves;
      std::vector<Work> next;
      process(level_options, i == 0, next);
      pending = std::move(next);
    }
  } else {
    std::vector<Work> next;
    process(options, true, next);
    pending = std::move(next);
  }
  result.unfactored.reserve(pending.size());
  for (const auto &work : pending)
    result.unfactored.insert(result.unfactored.end(), work.power, work.value);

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
