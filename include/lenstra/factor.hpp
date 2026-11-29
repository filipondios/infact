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

using Factors = std::map<mpz_class, unsigned>; // prime -> exponent, ordered by prime

/// How a prime came out of the factorization.
enum class Method {
  Primality,     // the input (or a cofactor handed to us) was already prime
  TrialDivision, // small prime, or the cofactor left after removing small primes
  PerfectPower,  // root of a perfect power
  Rho,           // Pollard rho split
  Ecm            // ECM split; b1, b2 and curves are the parameters actually used
};

struct FactorOrigin {
  Method method = Method::Primality;
  unsigned long b1 = 0; // only meaningful for Method::Ecm
  unsigned long b2 = 0; // 0 when stage 2 was disabled
  unsigned curves = 0;
};

/// Parameters of one ECM run that was actually attempted.
struct EcmParams {
  unsigned long b1 = 0;
  unsigned long b2 = 0;
  unsigned curves = 0;
};

struct Result {
  Factors primes;
  std::vector<mpz_class> unfactored;         // composite cofactors no method could split
  std::map<mpz_class, FactorOrigin> origins; // how each prime was found (first discovery)
  std::optional<EcmParams> last_ecm;         // last ECM run attempted; empty if none ran
  bool complete() const { return unfactored.empty(); }
};

/// Factorize n. Partial results are allowed (see Result::unfactored).
Result factorize(const mpz_class &n, const Options &options, Rng &rng, std::ostream &log);

} // namespace lenstra
