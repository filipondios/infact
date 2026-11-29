#pragma once

#include "lenstra/factor.hpp"
#include <gmpxx.h>

namespace lenstra {

struct TrialDivisionResult {
  Factors factors;    // small prime -> exponent
  mpz_class cofactor; // n with all primes <= 10000 removed
};

/// Extract every prime factor <= 10000 at once; the rest stays in `cofactor`.
TrialDivisionResult trial_division(const mpz_class &n);

} // namespace lenstra
