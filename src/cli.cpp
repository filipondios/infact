#include "lenstra/cli.hpp"
#include <CLI/CLI.hpp>
#include <algorithm>
#include <string>
#include <thread>
#include <utility>

namespace lenstra {
namespace {

constexpr unsigned long kMaxB1 = 1000000000UL;
constexpr unsigned long kMaxB2 = 1000000000000UL;
constexpr unsigned kMaxCurves = 1000000000U;
constexpr unsigned kMaxThreads = 1024;
constexpr std::size_t kMaxDigits = 100000;

constexpr bool is_ascii_space(char c) noexcept {
  return c == ' ' || c == '\t' || c == '\n' || c == '\v' || c == '\f' ||
         c == '\r';
}

int radix_of(Base base) noexcept {
  switch (base) {
  case Base::Bin:
    return 2;
  case Base::Oct:
    return 8;
  case Base::Hex:
    return 16;
  case Base::Dec:
    return 10;
  }
  return 10;
}

const char *name_of(Base base) noexcept {
  switch (base) {
  case Base::Bin:
    return "bin";
  case Base::Oct:
    return "oct";
  case Base::Hex:
    return "hex";
  case Base::Dec:
    return "dec";
  }
  return "dec";
}

} // namespace

std::optional<mpz_class> parse_integer(std::string_view text, Base base) {
  while (!text.empty() && is_ascii_space(text.front()))
    text.remove_prefix(1);
  while (!text.empty() && is_ascii_space(text.back()))
    text.remove_suffix(1);

  bool negative = false;
  if (!text.empty() && (text.front() == '+' || text.front() == '-')) {
    negative = text.front() == '-';
    text.remove_prefix(1);
  }

  // A 0x/0b/0o prefix is only accepted when it
  // matches the requested base.
  const int radix = radix_of(base);
  bool after_prefix = false;

  const auto has_prefix = [text](char lower) {
    return text.size() >= 2 && text[0] == '0' &&
           (text[1] == lower || text[1] == lower - 'a' + 'A');
  };

  if (radix == 16 && has_prefix('x')) {
    text.remove_prefix(2);
    after_prefix = true;
  }
  if (radix == 2 && has_prefix('b')) {
    text.remove_prefix(2);
    after_prefix = true;
  }
  if (radix == 8 && has_prefix('o')) {
    text.remove_prefix(2);
    after_prefix = true;
  }

  const auto digit = [radix](char c) -> int {
    if (c >= '0' && c <= '9') {
      const int v = c - '0';
      return v < radix ? v : -1;
    }
    if (radix == 16) {
      if (c >= 'a' && c <= 'f')
        return c - 'a' + 10;
      if (c >= 'A' && c <= 'F')
        return c - 'A' + 10;
    }
    return -1;
  };

  std::string digits;
  digits.reserve(text.size() + 1);
  bool prev_digit = false;

  for (std::size_t i = 0; i < text.size(); ++i) {
    const char c = text[i];
    if (digit(c) >= 0) {
      digits.push_back(c);
      prev_digit = true;
      after_prefix = false;

    } else if (c == '_') {
      // '_' only between digits or just after a base prefix,
      // and never doubled.
      if ((!prev_digit && !after_prefix) || i + 1 == text.size() ||
          digit(text[i + 1]) < 0)
        return std::nullopt;

      prev_digit = false;
      after_prefix = false;
    } else {
      return std::nullopt;
    }
  }

  if (digits.empty())
    return std::nullopt;
  if (negative)
    digits.insert(digits.begin(), '-');

  mpz_class out;
  if (mpz_set_str(out.get_mpz_t(), digits.c_str(), radix) != 0)
    return std::nullopt;
  return out;
}

ParseResult parse_args(int argc, const char *const argv[], std::ostream &out,
                       std::ostream &err) {
  CLI::App app{"lenstra"};
  std::string number_text, base_text = "dec", seed_text;
  unsigned curves = 100, rounds = 40, max_level = 5;
  const unsigned default_threads =
      std::max(1u, std::thread::hardware_concurrency());
  unsigned threads = default_threads;
  unsigned long b1 = 10000, b2 = 0;
  bool verbose = false, json = false;

  app.add_option("-n,--number", number_text, "number to factorize")->required();
  app.add_option("-b,--base", base_text, "input base (bin, oct, dec, hex)")
      ->check(CLI::IsMember({"bin", "oct", "dec", "hex"}));
  app.add_option("-c,--curves", curves, "maximum number of ECM curves");
  app.add_option("--rounds", rounds, "Miller-Rabin rounds for n >= 2^64");
  app.add_option("--b1", b1, "ECM smoothness bound");
  app.add_option("--b2", b2, "ECM stage 2 bound (0 disables)");
  app.add_option("--max-level", max_level, "highest auto-scaling level (1..5)");
  app.add_option("--threads", threads,
                 "ECM worker threads (default: hardware concurrency)");
  app.add_option("--seed", seed_text, "seed for the random number generator");
  app.add_flag("-v,--verbose", verbose, "verbose log on stderr");
  app.add_flag("--json", json, "emit structured JSON output");

  try {
    app.parse(argc, argv);
  } catch (const CLI::Error &e) {
    app.exit(e, out, err);
    return {std::nullopt, e.get_exit_code() == 0 ? 0 : 2};
  }

  if (curves < 1) {
    err << "--curves must be >= 1\n";
    return {std::nullopt, 2};
  }
  if (curves > kMaxCurves) {
    err << "--curves must be <= " << kMaxCurves << '\n';
    return {std::nullopt, 2};
  }
  if (rounds < 1) {
    err << "--rounds must be >= 1\n";
    return {std::nullopt, 2};
  }
  if (b1 < 2) {
    err << "--b1 must be >= 2\n";
    return {std::nullopt, 2};
  }
  if (b1 > kMaxB1) {
    err << "--b1 must be <= " << kMaxB1 << '\n';
    return {std::nullopt, 2};
  }
  if (b2 > kMaxB2) {
    err << "--b2 must be <= " << kMaxB2 << '\n';
    return {std::nullopt, 2};
  }

  // A stage 2 bound not above B1 leaves stage 2 empty. Checked only against an
  // explicit --b1: with auto-scaling B1 changes per level.
  if (app.count("--b2") != 0 && b2 != 0 && app.count("--b1") != 0 && b2 <= b1) {
    err << "--b2 must be 0 (stage 2 off) or greater than --b1\n";
    return {std::nullopt, 2};
  }
  if (max_level < 1 || max_level > 5) {
    err << "--max-level must be between 1 and 5\n";
    return {std::nullopt, 2};
  }
  if (threads < 1) {
    err << "--threads must be >= 1\n";
    return {std::nullopt, 2};
  }
  if (threads > kMaxThreads) {
    err << "--threads must be <= " << kMaxThreads << '\n';
    return {std::nullopt, 2};
  }

  Base base = Base::Dec;
  if (base_text == "bin")
    base = Base::Bin;
  else if (base_text == "oct")
    base = Base::Oct;
  else if (base_text == "hex")
    base = Base::Hex;

  std::optional<mpz_class> seed;
  if (!seed_text.empty()) {
    seed = parse_integer(seed_text, Base::Dec);
    if (!seed) {
      err << "'" << seed_text << "' is not a valid integer seed\n";
      return {std::nullopt, 2};
    }
  }

  auto number = parse_integer(number_text, base);
  if (!number) {
    err << "'" << number_text << "' is not a valid number in base "
        << name_of(base) << '\n';
    return {std::nullopt, 2};
  }
  if (*number < 2) {
    err << "--number must be >= 2\n";
    return {std::nullopt, 2};
  }
  if (mpz_sizeinbase(number->get_mpz_t(), 10) > kMaxDigits) {
    err << "--number has more than " << kMaxDigits << " digits: '"
        << number_text.substr(0, 40) << "...'\n";
    return {std::nullopt, 2};
  }

  Args args;
  args.number = std::move(*number);
  args.base = base;
  args.options.b1 = b1;
  if (app.count("--b2") != 0)
    args.options.b2 = b2;
  args.options.curves = curves;
  args.options.rounds = rounds;
  args.options.max_level = max_level;
  args.options.threads = threads;
  args.options.auto_params = app.get_option("--b1")->count() == 0 &&
                             app.get_option("--curves")->count() == 0;
  args.options.verbose = verbose;
  args.seed = seed;
  args.json = json;
  return {std::move(args), 0};
}

} // namespace lenstra
