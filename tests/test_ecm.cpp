#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>
#include <chrono>
#include <sstream>
#include <vector>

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

TEST_CASE("ecm keeps the same winner with 1, 2 and 4 threads",
          "[ecm][threads]") {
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
  auto loud_options = opts(10, 2, true);
  loud_options.threads =
      1; // lines come out as curves end: one thread keeps the order fixed
  (void)ecm(1009, loud_options, rng2,
            loud); // prime: no factor, both curves run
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
  REQUIRE_FALSE(
      ecm(mpz_class("4951760154835678088235319297"), opts(2, 1), rng, log)
          .has_value());
}

TEST_CASE("stage 1 plan splits lcm(1..b1) into blocks of prime powers",
          "[ecm][stage1]") {
  for (unsigned long b1 : {2UL, 30UL, 2000UL, 100000UL}) {
    const auto plan = make_stage1_plan(b1);
    REQUIRE(plan.block_end.size() == plan.block_multiplier.size());
    REQUIRE(plan.block_end.back() == plan.powers.size());

    mpz_class product = 1;
    std::size_t first = 0;
    for (std::size_t b = 0; b < plan.block_end.size();
         first = plan.block_end[b++]) {
      mpz_class block = 1;
      for (std::size_t i = first; i < plan.block_end[b]; ++i)
        block *= plan.powers[i];
      REQUIRE(block == plan.block_multiplier[b]);
      product *= block;
    }
    INFO("b1 = " << b1);
    REQUIRE(product == ecm_multiplier(b1));
  }
  REQUIRE(make_stage1_plan(1).powers.empty());
}

TEST_CASE(
    "stage 1 recovers most curves where every factor ends in the same block",
    "[ecm][stage1]") {
  // p ~ 10^5, q ~ 1.05 * 10^5, B1 = 10^4: the group orders are B1-smooth for
  // many sigmas, so plain gcd(z, n) is n. With the block replay almost all of
  // those curves still separate p from q (the old bit-prefix checkpoints lost
  // 454 of 2000).
  mpz_class p, q;
  mpz_nextprime(p.get_mpz_t(), mpz_class(100000).get_mpz_t());
  mpz_nextprime(q.get_mpz_t(), mpz_class(105000).get_mpz_t());
  const mpz_class n = p * q;
  const auto plan = make_stage1_plan(10000);

  int found = 0, lost = 0;
  for (int sigma = 6; sigma <= 2005; ++sigma) {
    const auto made = suyama(n, mpz_class(sigma));
    if (made.factor) {
      ++found;
      continue;
    }
    if (!made.params)
      continue;
    const auto stage1 = ecm_stage1(n, *made.params, plan);
    if (stage1.factor) {
      REQUIRE(*stage1.factor > 1);
      REQUIRE(*stage1.factor < n);
      REQUIRE(n % *stage1.factor == 0);
      ++found;
    } else if (stage1.z == 0) {
      ++lost;
    }
  }
  INFO("found = " << found << ", lost = " << lost);
  REQUIRE(lost < 20); // < 1 % of 2000
  REQUIRE(found > 1900);
}

TEST_CASE("stage 2 separates the primes term by term when the product is n",
          "[ecm][stage2]") {
  // Small primes and tiny bounds make several baby-step terms vanish mod both
  // primes at once. Looking only at the product gives up on those curves.
  const mpz_class n = mpz_class(10007) * 10009;
  const unsigned long b1 = 30, b2 = 3000;
  const auto plan = make_stage1_plan(b1);

  int by_stage2 = 0;
  for (int sigma = 6; sigma <= 3005; ++sigma) {
    const auto made = suyama(n, mpz_class(sigma));
    if (!made.params)
      continue;
    const auto stage1 = ecm_stage1(n, *made.params, plan);
    if (stage1.factor)
      continue;
    if (const auto factor = ecm_stage2(n, *made.params, stage1, b1, b2)) {
      REQUIRE(*factor > 1);
      REQUIRE(*factor < n);
      REQUIRE(n % *factor == 0);
      ++by_stage2;
    }
  }
  INFO("stage 2 successes = " << by_stage2);
  REQUIRE(by_stage2 >= 1420); // 1434 with the term replay, 1408 without it
}

TEST_CASE("F7: ecm no reserva memoria proporcional a curves ni a threads",
          "[ecm][limits]") {
  const mpz_class n = mpz_class(1000003) * 1000033;
  Options options;
  options.b1 = 1000;
  options.b2 = 0;
  options.curves = 4000000000U; // used to throw std::bad_alloc
  options.threads = 1000000;    // used to exhaust system resources
  options.verbose = true;
  Rng rng{mpz_class(5)};
  std::ostringstream log;
  std::optional<unsigned> winner;
  const auto d = ecm(n, options, rng, log, &winner);
  REQUIRE(d.has_value());
  REQUIRE(n % *d == 0);
  REQUIRE(winner.has_value());
  // Log lines only exist for launched curves.
  REQUIRE(log.str().find("Curve 0. b1=1000.") != std::string::npos);
}

namespace {

// A stream that remembers when each write reached it.
class TimedBuf : public std::stringbuf {
public:
  std::vector<std::chrono::steady_clock::time_point> writes;

protected:
  int sync() override {
    writes.push_back(std::chrono::steady_clock::now());
    return std::stringbuf::sync();
  }
};

} // namespace

TEST_CASE("P3: the verbose log appears while the curves run, not at the end",
          "[ecm][log]") {
  // A 30-digit prime: no curve can win, so all 8 run one after another on one
  // thread.
  mpz_class prime;
  mpz_nextprime(prime.get_mpz_t(),
                mpz_class("1000000000000000000000000000000").get_mpz_t());
  Options options;
  options.b1 = 20000;
  options.curves = 8;
  options.threads = 1;
  options.verbose = true;

  TimedBuf buffer;
  std::ostream log(&buffer);
  Rng rng{mpz_class(1)};
  const auto start = std::chrono::steady_clock::now();
  REQUIRE_FALSE(ecm(prime, options, rng, log).has_value());
  const auto end = std::chrono::steady_clock::now();

  REQUIRE(buffer.writes.size() == 8);
  const auto total = end - start;
  const auto spread = buffer.writes.back() - buffer.writes.front();
  // Printing everything at the end would put all writes within microseconds of
  // each other.
  REQUIRE(spread > total / 2);
}

TEST_CASE("P3: the verbose log names the winning curve and its sigma",
          "[ecm][log]") {
  const mpz_class n = mpz_class(1000003) * 1000033;
  Options options;
  options.b1 = 1000;
  options.b2 = 0;
  options.curves = 100;
  options.threads = 1;
  options.verbose = true;
  Rng rng{mpz_class(99)};
  std::ostringstream log;
  std::optional<unsigned> winner;
  REQUIRE(ecm(n, options, rng, log, &winner).has_value());
  REQUIRE(winner.has_value());

  const std::string text = log.str();
  const std::string curve = "Curve " + std::to_string(*winner) +
                            ". b1=1000. Using Montgomery curve sigma=";
  const auto line = text.find(curve);
  REQUIRE(line != std::string::npos);
  const auto sigma_begin = line + curve.size();
  const std::string sigma =
      text.substr(sigma_begin, text.find(' ', sigma_begin) - sigma_begin);
  REQUIRE(text.find("Curve " + std::to_string(*winner) +
                    " found the factor. sigma=" + sigma + "\n") !=
          std::string::npos);
}

TEST_CASE("P3: stage 1 and stage 2 poll the cancellation flag between blocks",
          "[ecm][cancel]") {
  mpz_class p, q;
  mpz_nextprime(p.get_mpz_t(), mpz_class("1000000000000").get_mpz_t());
  mpz_nextprime(
      q.get_mpz_t(),
      mpz_class("1000000000000000000000000000000000000000000").get_mpz_t());
  const mpz_class n = p * q;
  const auto made = suyama(n, mpz_class(1000));
  REQUIRE(made.params.has_value());
  const auto plan = make_stage1_plan(20000);
  REQUIRE(plan.block_end.size() > 5);

  // Cancelled from the start: nothing is walked and the point is marked
  // useless.
  const auto none = ecm_stage1(n, *made.params, plan, [] { return true; });
  REQUIRE_FALSE(none.factor.has_value());
  REQUIRE(none.z == 0);

  // Cancelled on the 4th poll: exactly 4 polls, i.e. it stopped within the 4th
  // block.
  int polls = 0;
  const auto some =
      ecm_stage1(n, *made.params, plan, [&] { return ++polls == 4; });
  REQUIRE(polls == 4);
  REQUIRE(some.z == 0);

  // Without cancellation the same curve completes (and polls once per block).
  polls = 0;
  const auto full = ecm_stage1(n, *made.params, plan, [&] {
    ++polls;
    return false;
  });
  REQUIRE(polls == static_cast<int>(plan.block_end.size()));
  REQUIRE(full.z != 0);

  // Stage 2 polls once per batch of giant steps and gives up when asked to.
  polls = 0;
  REQUIRE_FALSE(ecm_stage2(n, *made.params, full, 20000, 2000000, [&] {
                  ++polls;
                  return polls == 3;
                }).has_value());
  REQUIRE(polls == 3);
}

TEST_CASE("P3: cancelling higher curves does not change the winner for any "
          "thread count",
          "[ecm][threads]") {
  // Several curves succeed for these numbers, so the cancellation of higher
  // indices is exercised.
  const mpz_class n = mpz_class(1000003) * 1000033 * 1000037;
  for (long seed = 1; seed <= 12; ++seed) {
    Options options;
    options.b1 = 300;
    options.curves = 60;
    std::optional<unsigned> baseline;
    mpz_class expected;
    for (unsigned threads : {1u, 3u, 8u}) {
      options.threads = threads;
      Rng rng{mpz_class(seed)};
      std::ostringstream log;
      std::optional<unsigned> winner;
      const auto d = ecm(n, options, rng, log, &winner);
      INFO("seed = " << seed << ", threads = " << threads);
      REQUIRE(d.has_value());
      if (threads == 1) {
        baseline = winner;
        expected = *d;
      }
      REQUIRE(winner == baseline);
      REQUIRE(*d == expected);
    }
  }
}
