// STUB (T2.4): replaced by the owning task. Fails loudly until then.
#include "lenstra/perfect_power.hpp"

#include <stdexcept>

namespace lenstra {

std::optional<mpz_class> perfect_power_root(const mpz_class&) {
  throw std::logic_error("lenstra::perfect_power_root: not implemented (stub, T2.4)");
}

}  // namespace lenstra
