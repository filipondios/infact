// STUB (T1.6): replaced by the owning task. Fails loudly until then.
#include "lenstra/factor.hpp"

#include <stdexcept>

namespace lenstra {

Result factorize(const mpz_class&, const Options&, Rng&, std::ostream&) {
  throw std::logic_error("lenstra::factorize: not implemented (stub, T1.6)");
}

}  // namespace lenstra
