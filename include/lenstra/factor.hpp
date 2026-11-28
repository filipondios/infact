#pragma once
#include <gmpxx.h>

#include <iosfwd>
#include <map>
#include <optional>
#include <vector>

#include "lenstra/rng.hpp"

namespace lenstra {

struct Options {
  unsigned long b1 = 10000;        // ECM smoothness bound
  std::optional<unsigned long> b2; // stage 2 bound; empty -> 100 * b1
  unsigned curves = 100;           // maximum number of ECM curves
  unsigned rounds = 40;            // extra Miller-Rabin rounds for large n
  bool verbose = false;
};

using Factors = std::map<mpz_class, unsigned>; // prime -> exponent, ordered by prime

struct Result {
  Factors primes;
  std::vector<mpz_class> unfactored; // composite cofactors no method could split
  bool complete() const { return unfactored.empty(); }
};

/// Factorize n. Partial results are allowed (see Result::unfactored).
Result factorize(const mpz_class &n, const Options &options, Rng &rng, std::ostream &log);

} // namespace lenstra
