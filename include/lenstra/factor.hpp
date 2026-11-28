#pragma once
// Public types and the orchestrator (T1.6).
// No function of the library uses global state or writes to std::cout:
// diagnostics go to the `log` stream passed by the caller.
#include <iosfwd>
#include <map>
#include <vector>

#include <gmpxx.h>

#include "lenstra/rng.hpp"

namespace lenstra {

struct Options {
  unsigned long b1 = 10000;  // ECM smoothness bound
  unsigned curves = 100;     // maximum number of ECM curves
  unsigned rounds = 40;      // extra Miller-Rabin rounds for large n
  bool verbose = false;
};

using Factors = std::map<mpz_class, unsigned>;  // prime -> exponent, ordered by prime

struct Result {
  Factors primes;
  std::vector<mpz_class> unfactored;  // composite cofactors no method could split
  bool complete() const { return unfactored.empty(); }
};

/// Factorize n. Partial results are allowed (see Result::unfactored).
Result factorize(const mpz_class& n, const Options& options, Rng& rng, std::ostream& log);

}  // namespace lenstra
