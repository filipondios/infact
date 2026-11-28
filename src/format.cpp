// STUB (T1.4): replaced by the owning task. Fails loudly until then.
#include "lenstra/format.hpp"

#include <stdexcept>

namespace lenstra {

std::string format_number(const mpz_class&, Base) {
  throw std::logic_error("lenstra::format_number: not implemented (stub, T1.4)");
}
std::string format_result(const mpz_class&, const Factors&, Base) {
  throw std::logic_error("lenstra::format_result: not implemented (stub, T1.4)");
}
std::string format_failure(const mpz_class&, const Options&, Base) {
  throw std::logic_error("lenstra::format_failure: not implemented (stub, T1.4)");
}
std::string json_success(const mpz_class&, const Factors&, const Options&, double) {
  throw std::logic_error("lenstra::json_success: not implemented (stub, T1.4)");
}
std::string json_failure(const mpz_class&, const std::string&) {
  throw std::logic_error("lenstra::json_failure: not implemented (stub, T1.4)");
}

}  // namespace lenstra
