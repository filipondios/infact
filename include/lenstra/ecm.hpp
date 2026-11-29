#pragma once

#include "lenstra/factor.hpp" // Options
#include "lenstra/montgomery.hpp"
#include "lenstra/rng.hpp"
#include <cstddef>
#include <functional>
#include <gmpxx.h>
#include <iosfwd>
#include <optional>
#include <vector>

namespace lenstra {

/// Product of the highest power of each prime <= b1, i.e. lcm(1..b1).
mpz_class ecm_multiplier(unsigned long b1);

/// Stage 1 multiplier lcm(1..b1) split into consecutive blocks of prime powers.
/// Built once per ECM run and shared (read-only) by every curve.
struct Stage1Plan {
  std::vector<unsigned long> powers; // p^e <= b1 with e maximal, ascending in p
  std::vector<std::size_t>
      block_end; // exclusive end of each block inside `powers`
  std::vector<mpz_class>
      block_multiplier; // product of the prime powers of each block
};

Stage1Plan make_stage1_plan(unsigned long b1);

/// Stage 1 on one curve: multiplies the base point block by block, with one gcd
/// per block. If a block's gcd is n (every prime of n has its group order
/// dividing the walk so far), the block is replayed prime power by prime power
/// from the point before it, so the primes that finish earlier are still
/// separated. Returns the factor, or the final point; z == 0 means gcd == n
/// could not be resolved and the curve is useless. `cancelled`, when given, is
/// polled between blocks; returning true abandons the curve (z == 0).
LadderResult ecm_stage1(const mpz_class &n, const SuyamaParams &params,
                        const Stage1Plan &plan,
                        const std::function<bool()> &cancelled = {});

/// A divisor d with 1 < d < n, or nullopt after options.curves curves.
/// Verbose output goes to `log` as each curve ends (one line per curve, in
/// completion order, so with several threads the order varies), followed by the
/// winning curve's index and sigma.
std::optional<mpz_class> ecm(const mpz_class &n, const Options &options,
                             Rng &rng, std::ostream &log,
                             std::optional<unsigned> *winner = nullptr);

} // namespace lenstra
