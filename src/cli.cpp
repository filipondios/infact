// STUB (T1.4): replaced by the owning task. Fails loudly until then.
#include "lenstra/cli.hpp"

#include <stdexcept>

#include <CLI/CLI.hpp>  // keeps the cli11 dependency exercised from the skeleton on

namespace lenstra {

ParseResult parse_args(int, const char* const[], std::ostream&, std::ostream&) {
  CLI::App app{"lenstra"};  // T1.4 builds the real option set here
  (void)app;
  throw std::logic_error("lenstra::parse_args: not implemented (stub, T1.4)");
}

std::optional<mpz_class> parse_integer(std::string_view, Base) {
  throw std::logic_error("lenstra::parse_integer: not implemented (stub, T1.4)");
}

}  // namespace lenstra
