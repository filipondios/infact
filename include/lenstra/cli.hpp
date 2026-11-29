#pragma once

#include "lenstra/factor.hpp"
#include "lenstra/format.hpp"
#include <gmpxx.h>
#include <iosfwd>
#include <optional>
#include <string_view>

namespace lenstra {

struct Args {
  mpz_class number;
  Base base = Base::Dec;
  Options options;
  std::optional<mpz_class> seed;
  bool json = false;
};

struct ParseResult {
  std::optional<Args> args; // empty: the caller must exit with exit_code
  int exit_code = 0;        // help -> 0, any usage error -> 2
};

/// Parse argv. Help goes to `out`, usage errors to `err`.
ParseResult parse_args(int argc, const char *const argv[], std::ostream &out,
                       std::ostream &err);

/// Strict decimal/prefixed integer parser: edge whitespace, sign, '_' only
/// between digits or after the prefix, 0x/0b/0o prefix only if it matches the
/// base. ASCII only. nullopt when invalid.
std::optional<mpz_class> parse_integer(std::string_view text, Base base);

} // namespace lenstra
