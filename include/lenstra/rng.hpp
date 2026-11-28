#pragma once
// Deterministic random source (T1.3). Wraps gmp_randclass (Mersenne Twister).
// The same seed reproduces the same C++ run; it does NOT reproduce Python's
// curves. Do not use <random> distributions (implementation-defined).
#include <gmpxx.h>

namespace lenstra {

class Rng {
 public:
  Rng();                                // seeded from std::random_device
  explicit Rng(const mpz_class& seed);  // reproducible

  Rng(const Rng&) = delete;
  Rng& operator=(const Rng&) = delete;

  /// Uniform integer in [0, bound). Precondition: bound > 0.
  mpz_class below(const mpz_class& bound);
  /// Uniform integer in [lo, hi]. Precondition: lo <= hi.
  mpz_class between(const mpz_class& lo, const mpz_class& hi);
  /// The seed in use (useful to print the seed of a random run).
  const mpz_class& seed() const noexcept { return seed_; }

 private:
  mpz_class seed_;
  gmp_randclass state_;
};

}  // namespace lenstra
