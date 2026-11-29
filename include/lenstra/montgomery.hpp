#pragma once

#include <functional>
#include <gmpxx.h>
#include <optional>

namespace lenstra {

struct SuyamaParams {
  mpz_class x, z, a24; // base point (X:Z) with Z = 1, and (A+2)/4
};

struct ParamResult {
  std::optional<SuyamaParams> params;
  std::optional<mpz_class> factor;
};

/// Suyama parametrization for sigma >= 6. A failed inversion yields a factor
/// when its gcd with n is non-trivial; g == n discards sigma.
ParamResult suyama(const mpz_class &n, const mpz_class &sigma);

struct LadderResult {
  mpz_class x, z;
  std::optional<mpz_class> factor;
};

/// Montgomery ladder over k in XZ coordinates, with gcd checkpoints.
LadderResult montgomery_ladder(const mpz_class &n, const SuyamaParams &params,
                               const mpz_class &k);

/// Same ladder starting from an arbitrary point (used by stage 2).
LadderResult montgomery_ladder_from(const mpz_class &n,
                                    const SuyamaParams &params,
                                    const mpz_class &bx, const mpz_class &bz,
                                    const mpz_class &k);

/// Stage 2 continuation for orders with one large prime in (b1, b2].
/// `cancelled`, when given, is polled between batches of giant steps; returning
/// true abandons the curve (nullopt).
std::optional<mpz_class>
ecm_stage2(const mpz_class &n, const SuyamaParams &params,
           const LadderResult &q, unsigned long b1, unsigned long b2,
           const std::function<bool()> &cancelled = {});

} // namespace lenstra
