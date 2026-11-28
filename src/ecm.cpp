#include "lenstra/ecm.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <limits>
#include <ostream>
#include <sstream>
#include <stop_token>
#include <string>
#include <thread>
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

/// Per-curve RNG seed: independent of the order in which threads run.
mpz_class curve_seed(const mpz_class &base, const mpz_class &n, unsigned long b1, unsigned index) {
  return base + n * 1000003UL + mpz_class(b1) * 1000003UL + mpz_class(index);
}

std::optional<mpz_class> try_curve(const mpz_class &n, const Options &options, const mpz_class &k,
                                   const mpz_class &seed, unsigned index, std::string &log_line) {
  Rng rng(seed);
  const mpz_class hi = n > 7 ? mpz_class(n - 1) : mpz_class(6);
  const mpz_class sigma = rng.between(6, hi);
  const auto params = suyama(n, sigma);
  if (params.factor)
    return params.factor;
  if (!params.params)
    return std::nullopt;
  if (options.verbose) {
    std::ostringstream line;
    line << "Curve " << index << ". b1=" << options.b1 << ". Using Montgomery curve sigma=" << sigma
         << " A24=" << params.params->a24 << '\n';
    log_line = line.str();
  }
  const auto ladder = montgomery_ladder(n, *params.params, k);
  if (ladder.factor)
    return ladder.factor;
  mpz_class g;
  mpz_gcd(g.get_mpz_t(), ladder.z.get_mpz_t(), n.get_mpz_t());
  if (g > 1 && g < n)
    return g;
  const unsigned long b2 = options.b2.value_or(100UL * options.b1);
  if (b2 > options.b1) {
    if (const auto factor = ecm_stage2(n, *params.params, ladder, options.b1, b2))
      return factor;
  }
  return std::nullopt;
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
                             std::ostream &log, std::optional<unsigned> *winner) {
  if (options.curves == 0)
    return std::nullopt;
  const mpz_class k = ecm_multiplier(options.b1);
  const mpz_class base = rng.seed();
  unsigned threads = options.threads;
  if (threads == 0) {
    const unsigned detected = std::thread::hardware_concurrency();
    threads = detected == 0 ? 1 : detected;
  }
  threads = std::min(threads, options.curves);

  std::atomic<unsigned> next{0};
  constexpr unsigned kNoWinner = std::numeric_limits<unsigned>::max();
  std::atomic<unsigned> best_index{kNoWinner};
  std::vector<std::optional<mpz_class>> results(options.curves);
  std::vector<std::string> log_lines(options.curves);
  std::stop_source stop;

  auto worker = [&](std::stop_token token) {
    while (!token.stop_requested()) {
      const unsigned i = next.fetch_add(1);
      if (i >= options.curves || i > best_index.load())
        break;
      auto factor = try_curve(n, options, k, curve_seed(base, n, options.b1, i), i, log_lines[i]);
      results[i] = factor;
      if (factor) {
        unsigned expected = best_index.load();
        while (i < expected && !best_index.compare_exchange_weak(expected, i))
          ;
        if (i == 0)
          stop.request_stop();
      }
    }
  };

  std::vector<std::jthread> pool;
  pool.reserve(threads);
  for (unsigned t = 0; t < threads; ++t)
    pool.emplace_back(worker, stop.get_token());
  for (auto &thread : pool)
    thread.join();

  if (options.verbose)
    for (const auto &line : log_lines)
      log << line;
  const unsigned best = best_index.load();
  if (winner)
    *winner = best < options.curves ? std::optional<unsigned>(best) : std::nullopt;
  return best < options.curves ? results[best] : std::nullopt;
}

} // namespace lenstra
