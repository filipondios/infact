#include "lenstra/factor.hpp"
#include "lenstra/ecm.hpp"
#include "lenstra/perfect_power.hpp"
#include "lenstra/primality.hpp"
#include "lenstra/rho.hpp"
#include "lenstra/trial_division.hpp"
#include <algorithm>
#include <iterator>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace lenstra {
namespace {

struct Work {
  mpz_class value;
  unsigned power = 1;
  // A value no one has tried to split yet. Trial division and Pollard rho run
  // once per value, so a value that survived a level (fresh == false) does not
  // pay for them again, while any new cofactor created at a higher level does.
  bool fresh = true;
  FactorOrigin
      origin; // how this value was obtained, inherited by the primes it yields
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

bool valid_divisor(const mpz_class &d, const mpz_class &n) {
  return d > 1 && d < n && n % d == 0;
}

} // namespace

Result factorize(const mpz_class &n, const Options &options, Rng &rng,
                 std::ostream &log) {
  if (n < 1)
    throw std::invalid_argument("factorize: n must be >= 1");

  Result result;
  if (n == 1)
    return result;

  std::vector<Work> pending{{n, 1, true, {Method::Primality, 0, 0, 0}}};
  auto note = [&](const mpz_class &prime, const FactorOrigin &origin) {
    result.origins.try_emplace(prime, origin);
  };

  auto process = [&](const Options &o, std::vector<Work> &next) {
    while (!pending.empty()) {
      const Work current = std::move(pending.back());
      pending.pop_back();
      if (current.value == 1)
        continue;
      const mpz_class &value = current.value;

      if (is_prime(value, options.rounds)) {
        result.primes[value] += current.power;
        note(value, current.origin);
        continue;
      }

      if (current.fresh) {
        const auto small = trial_division(value);
        if (!small.factors.empty()) {
          const FactorOrigin by_trial{Method::TrialDivision, 0, 0, 0};
          for (const auto &[p, e] : small.factors) {
            result.primes[p] += current.power * e;
            note(p, by_trial);
          }
          if (options.verbose)
            log << "Found " << small.factors.size()
                << " small factor(s) by trial division\n";
          if (small.cofactor > 1)
            pending.push_back({small.cofactor, current.power, true, by_trial});
          continue;
        }
      }

      if (const auto root = perfect_power_root(value);
          root && valid_divisor(*root, value)) {
        mpz_class exact_root;
        const auto exponent = mpz_remove(exact_root.get_mpz_t(),
                                         value.get_mpz_t(), root->get_mpz_t());
        pending.push_back({*root,
                           current.power * static_cast<unsigned>(exponent),
                           true,
                           {Method::PerfectPower, 0, 0, 0}});
        continue;
      }

      if (current.fresh) {
        if (const auto rho = pollard_rho(value, rng);
            rho && valid_divisor(*rho, value)) {
          if (options.verbose)
            log << "Found factor " << *rho << " by Pollard rho\n";
          const FactorOrigin by_rho{Method::Rho, 0, 0, 0};
          pending.push_back({*rho, current.power, true, by_rho});
          pending.push_back({value / *rho, current.power, true, by_rho});
          continue;
        }
      }

      const unsigned long b2 = o.b2.value_or(100UL * o.b1);
      result.last_ecm = EcmParams{o.b1, b2, o.curves};
      const auto d = ecm(value, o, rng, log);
      if (!d || !valid_divisor(*d, value)) {
        next.push_back({current.value, current.power, false, current.origin});
        continue;
      }
      const FactorOrigin by_ecm{Method::Ecm, o.b1, b2, o.curves};
      if (options.verbose)
        log << "Found factor " << *d << " by ECM\n";
      pending.push_back({*d, current.power, true, by_ecm});
      pending.push_back({value / *d, current.power, true, by_ecm});
    }
  };

  if (options.auto_params) {
    const unsigned levels =
        std::min(options.max_level, static_cast<unsigned>(std::size(kLevels)));
    for (unsigned i = 0; i < levels && !pending.empty(); ++i) {
      Options level_options = options;
      level_options.b1 = kLevels[i].b1;
      if (!level_options.b2)
        level_options.b2 = kLevels[i].b2;
      level_options.curves = kLevels[i].curves;
      std::vector<Work> next;
      process(level_options, next);
      pending = std::move(next);
    }
  } else {
    std::vector<Work> next;
    process(options, next);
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
