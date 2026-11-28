#pragma once
#include <gmpxx.h>

#include <iosfwd>
#include <map>
#include <optional>
#include <utility>
#include <vector>

#include "lenstra/rng.hpp"

namespace lenstra {

struct Options {
  unsigned long b1 = 10000;        // ECM smoothness bound
  std::optional<unsigned long> b2; // stage 2 bound; empty -> 100 * b1
  unsigned curves = 100;           // maximum number of ECM curves
  unsigned rounds = 40;            // extra Miller-Rabin rounds for large n
  bool verbose = false;
  bool auto_params = true; // scale B1 / curves unless either was given
  unsigned max_level = 5;  // 1..5, only used with auto_params
  unsigned threads = 0;    // 0 -> hardware_concurrency (at least 1)
};

using Factors = std::map<mpz_class, unsigned>;                // prime -> exponent, ordered by prime
using FactorBounds = std::pair<unsigned long, unsigned long>; // B1, B2 that found a prime

struct Result {
  Factors primes;
  std::vector<mpz_class> unfactored;        // composite cofactors no method could split
  std::map<mpz_class, FactorBounds> bounds; // only filled when auto_params is on
  bool complete() const { return unfactored.empty(); }
};

/// Factorize n. Partial results are allowed (see Result::unfactored).
Result factorize(const mpz_class &n, const Options &options, Rng &rng, std::ostream &log);

} // namespace lenstra
