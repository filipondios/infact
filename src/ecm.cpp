#include "lenstra/ecm.hpp"
#include "lenstra/montgomery.hpp"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <functional>
#include <limits>
#include <mutex>
#include <ostream>
#include <sstream>
#include <stop_token>
#include <string>
#include <thread>
#include <utility>
#include <vector>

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

/// Per-curve RNG seed: independent of the order in which threads run.
mpz_class curve_seed(const mpz_class &base, const mpz_class &n,
                     unsigned long b1, unsigned index) {
  return base + n * 1000003UL + mpz_class(b1) * 1000003UL + mpz_class(index);
}

mpz_class curve_sigma(const mpz_class &n, const mpz_class &seed) {
  Rng rng(seed);
  const mpz_class hi = n > 7 ? mpz_class(n - 1) : mpz_class(6);
  return rng.between(6, hi);
}

std::optional<mpz_class> try_curve(const mpz_class &n, const Options &options,
                                   const Stage1Plan &plan,
                                   const mpz_class &seed, unsigned index,
                                   std::string &log_line,
                                   const std::function<bool()> &cancelled) {
  const mpz_class sigma = curve_sigma(n, seed);
  const auto params = suyama(n, sigma);

  if (params.factor)
    return params.factor;
  if (!params.params)
    return std::nullopt;

  if (options.verbose) {
    std::ostringstream line;
    line << "Curve " << index << ". b1=" << options.b1
         << ". Using Montgomery curve sigma=" << sigma
         << " A24=" << params.params->a24 << '\n';
    log_line = line.str();
  }

  const auto ladder = ecm_stage1(n, *params.params, plan, cancelled);
  if (ladder.factor)
    return ladder.factor;
  if (cancelled && cancelled())
    return std::nullopt;

  const unsigned long b2 = options.b2.value_or(100UL * options.b1);
  if (b2 > options.b1) {
    if (const auto factor =
            ecm_stage2(n, *params.params, ladder, options.b1, b2, cancelled))
      return factor;
  }
  return std::nullopt;
}

// Large enough that the per-block gcd and ladder restart cost nothing,
// small enough that a block rarely holds the last prime of every factor.
constexpr std::size_t kBlockBits = 1024;
// More threads than this only costs memory
constexpr unsigned kMaxThreads = 1024;

} // namespace

Stage1Plan make_stage1_plan(unsigned long b1) {
  Stage1Plan plan;
  mpz_class block = 1;

  for (unsigned long p : primes_up_to(b1)) {
    unsigned long power = p;
    while (power <= b1 / p)
      power *= p;
    if (!plan.powers.empty() &&
        mpz_sizeinbase(block.get_mpz_t(), 2) + 64 > kBlockBits) {
      plan.block_end.push_back(plan.powers.size());
      plan.block_multiplier.push_back(std::move(block));
      block = 1;
    }
    plan.powers.push_back(power);
    block *= power;
  }
  if (!plan.powers.empty()) {
    plan.block_end.push_back(plan.powers.size());
    plan.block_multiplier.push_back(std::move(block));
  }
  return plan;
}

LadderResult ecm_stage1(const mpz_class &n, const SuyamaParams &params,
                        const Stage1Plan &plan,
                        const std::function<bool()> &cancelled) {
  LadderResult point;
  point.x = params.x;
  point.z = params.z;
  std::size_t first = 0;

  for (std::size_t b = 0; b < plan.block_end.size();
       first = plan.block_end[b++]) {
    if (cancelled && cancelled()) {
      // mark it useless
      point.x = 0;
      point.z = 0;
      return point;
    }

    auto next = montgomery_ladder_from(n, params, point.x, point.z,
                                       plan.block_multiplier[b]);
    if (next.factor)
      return next;

    // z is reduced mod n, so gcd(z, n) == 1
    // or a factor already reported
    if (next.z != 0) {
      point = std::move(next);
      continue;
    }

    // gcd == n: replay this block one prime power at
    // a time from the saved point.
    for (std::size_t i = first; i < plan.block_end[b]; ++i) {
      next = montgomery_ladder_from(n, params, point.x, point.z,
                                    mpz_class(plan.powers[i]));
      if (next.factor)
        return next;

      // a single prime power already
      // kills every prime of n
      if (next.z == 0) {
        next.x = 0;
        return next;
      }
      point = std::move(next);
    }
  }
  return point;
}

mpz_class ecm_multiplier(unsigned long b1) {
  std::vector<mpz_class> factors;

  for (unsigned long p : primes_up_to(b1)) {
    unsigned long power = p;
    while (power <= b1 / p)
      power *= p;
    factors.emplace_back(power);
  }

  // Pairwise product tree: linear work instead of one
  // big multiplication per prime.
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

std::optional<mpz_class> ecm(const mpz_class &n, const Options &options,
                             Rng &rng, std::ostream &log,
                             std::optional<unsigned> *winner) {
  if (options.curves == 0)
    return std::nullopt;

  const Stage1Plan plan = make_stage1_plan(options.b1);
  const mpz_class base = rng.seed();
  unsigned threads = options.threads;

  if (threads == 0) {
    const unsigned detected = std::thread::hardware_concurrency();
    threads = detected == 0 ? 1 : detected;
  }
  threads = std::min({threads, options.curves, kMaxThreads});

  std::atomic<unsigned> next{0};
  constexpr unsigned kNoWinner = std::numeric_limits<unsigned>::max();
  std::atomic<unsigned> best_index{kNoWinner};

  // Only the curves that were actually launched leave a trace: the factor of
  // the best one and, when verbose, one log line per launched curve. Nothing is
  // sized by options.curves, which may be in the billions.
  std::mutex guard;
  std::optional<mpz_class> best_factor;
  std::stop_source stop;

  auto worker = [&](std::stop_token token) {
    while (!token.stop_requested()) {
      const unsigned i = next.fetch_add(1);
      if (i >= options.curves || i > best_index.load())
        break;

      // The lowest successful index wins, so once a lower curve has won this
      // one cannot change the result and stops at the next block boundary.
      const std::function<bool()> cancelled = [&] {
        return best_index.load() < i;
      };

      std::string line;
      bool won = false;
      auto factor =
          try_curve(n, options, plan, curve_seed(base, n, options.b1, i), i,
                    line, cancelled);

      {
        const std::lock_guard lock(guard);
        if (!line.empty())
          log << line << std::flush;

        if (factor && i < best_index.load()) {
          best_factor = std::move(factor);
          best_index.store(i);
          won = true;
        }
      }
      if (won && i == 0)
        stop.request_stop();
    }
  };

  std::vector<std::jthread> pool;
  pool.reserve(threads);

  for (unsigned t = 0; t < threads; ++t)
    pool.emplace_back(worker, stop.get_token());
  for (auto &thread : pool)
    thread.join();

  const unsigned best = best_index.load();
  if (winner)
    *winner =
        best < options.curves ? std::optional<unsigned>(best) : std::nullopt;
  if (best >= options.curves)
    return std::nullopt;
  if (options.verbose)
    log << "Curve " << best << " found the factor. sigma="
        << curve_sigma(n, curve_seed(base, n, options.b1, best)) << '\n';
  return best_factor;
}

} // namespace lenstra
