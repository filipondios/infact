// T1.3 owns this file. Functional from the start because every other group links it.
#include "lenstra/rng.hpp"

#include <random>

namespace lenstra {

namespace {
mpz_class seed_from_random_device() {
  std::random_device rd;
  mpz_class seed = 0;
  for (int i = 0; i < 4; ++i) {  // 4 x 32 bits
    seed <<= 32;
    seed += mpz_class(static_cast<unsigned long>(rd()));
  }
  return seed;
}
}  // namespace

Rng::Rng() : Rng(seed_from_random_device()) {}

Rng::Rng(const mpz_class& seed) : seed_(seed), state_(gmp_randinit_mt) { state_.seed(seed_); }

mpz_class Rng::below(const mpz_class& bound) { return state_.get_z_range(bound); }

mpz_class Rng::between(const mpz_class& lo, const mpz_class& hi) {
  return lo + state_.get_z_range(hi - lo + 1);
}

}  // namespace lenstra
