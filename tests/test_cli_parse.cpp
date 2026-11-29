#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lenstra/cli.hpp"

using namespace lenstra;

namespace {

struct Run {
  ParseResult result;
  std::string out;
  std::string err;
};

Run run(const std::vector<std::string> &argv_tail) {
  std::vector<std::string> all{"lenstra"};
  all.insert(all.end(), argv_tail.begin(), argv_tail.end());
  std::vector<const char *> argv;
  for (const auto &a : all)
    argv.push_back(a.c_str());
  std::ostringstream out, err;
  ParseResult r =
      parse_args(static_cast<int>(argv.size()), argv.data(), out, err);
  return {std::move(r), out.str(), err.str()};
}

} // namespace

TEST_CASE("parse_integer: reglas estrictas de int(s, base)",
          "[cli][parse_integer]") {
  struct Case {
    std::string_view text;
    Base base;
    std::string value; // vacío == inválido
  };
  const std::vector<Case> cases = {
      {" +1_000 ", Base::Dec, "1000"},
      {"1_000", Base::Dec, "1000"},
      {"-5", Base::Dec, "-5"},
      {"+0", Base::Dec, "0"},
      {"0", Base::Dec, "0"},
      {"0x10", Base::Hex, "16"},
      {"0X10", Base::Hex, "16"},
      {"0x_10", Base::Hex, "16"},
      {"4DEDD4133315C883", Base::Hex, "5615377489327409283"},
      {"0b101", Base::Bin, "5"},
      {"0o17", Base::Oct, "15"},
      {"17", Base::Oct, "15"},
      {"0x10", Base::Dec, ""},
      {"0b101", Base::Dec, ""},
      {"1__0", Base::Dec, ""},
      {"_10", Base::Dec, ""},
      {"10_", Base::Dec, ""},
      {"0x", Base::Hex, ""},
      {"15", Base::Bin, ""},
      {"1 0", Base::Dec, ""},
      {"", Base::Dec, ""},
      {"-", Base::Dec, ""},
      {"\u0663\u0663", Base::Dec, ""}, // sólo ASCII, divergencia documentada
  };
  for (const auto &c : cases) {
    INFO("text='" << c.text << "'");
    const auto got = parse_integer(c.text, c.base);
    if (c.value.empty()) {
      REQUIRE_FALSE(got.has_value());
    } else {
      REQUIRE(got.has_value());
      REQUIRE(got->get_str() == c.value);
    }
  }
}

TEST_CASE("parse_integer: acepta 5000 dígitos decimales",
          "[cli][parse_integer]") {
  const std::string digits(5000, '1');
  const auto got = parse_integer(digits, Base::Dec);
  REQUIRE(got.has_value());
  REQUIRE(got->get_str() == digits);
}

TEST_CASE("parse_args: tabla de casos de uso", "[cli]") {
  struct Case {
    std::vector<std::string> args;
    int exit_code;
    std::string number; // decimal, sólo cuando exit_code == 0
    Base base = Base::Dec;
  };
  const std::vector<Case> cases = {
      {{"-n", "561"}, 0, "561"},
      {{"-n", "104729"}, 0, "104729"},
      {{"-n", "15"}, 0, "15"},
      {{"-n", "0x10", "-b", "hex"}, 0, "16", Base::Hex},
      {{"-n", "0x10", "-b", "dec"}, 2, ""},
      {{"-n", "1"}, 2, ""},
      {{"-n", "0"}, 2, ""},
      {{"-n", "-5"}, 2, ""},
      {{"-n", "15", "--curves", "0"}, 2, ""},
      {{"-n", "15", "--rounds", "0"}, 2, ""},
      {{"-n", "15", "--b1", "1"}, 2, ""},
      {{"-n", "15", "-b", "foo"}, 2, ""},
      {{"-n", "xyz"}, 2, ""},
      {{"-n", "1__0"}, 2, ""},
      {{"-n", "15", "-b", "bin"}, 2, ""},
      {{}, 2, ""},
  };
  for (const auto &c : cases) {
    INFO("argv size=" << c.args.size());
    const auto r = run(c.args);
    REQUIRE(r.result.exit_code == c.exit_code);
    if (c.exit_code == 0) {
      REQUIRE(r.result.args.has_value());
      REQUIRE(r.result.args->number.get_str() == c.number);
      REQUIRE(r.result.args->base == c.base);
    } else {
      REQUIRE_FALSE(r.result.args.has_value());
    }
  }
}

TEST_CASE("parse_args: opciones y valores por defecto", "[cli]") {
  const auto plain = run({"-n", "15"});
  REQUIRE(plain.result.args.has_value());
  REQUIRE(plain.result.args->options.b1 == 10000);
  REQUIRE(plain.result.args->options.curves == 100);
  REQUIRE(plain.result.args->options.rounds == 40);
  REQUIRE_FALSE(plain.result.args->options.verbose);
  REQUIRE_FALSE(plain.result.args->json);
  REQUIRE_FALSE(plain.result.args->seed.has_value());

  const auto full = run({"-n", "15", "--seed", "7", "-v", "--json", "--b1",
                         "500", "-c", "7", "--rounds", "9"});
  REQUIRE(full.result.args.has_value());
  const Args &a = *full.result.args;
  REQUIRE(a.options.b1 == 500);
  REQUIRE(a.options.curves == 7);
  REQUIRE(a.options.rounds == 9);
  REQUIRE(a.options.verbose);
  REQUIRE(a.json);
  REQUIRE(a.seed.has_value());
  REQUIRE(a.seed->get_str() == "7");
}

TEST_CASE("parse_args: mensajes de validación", "[cli]") {
  REQUIRE(run({"-n", "1"}).err.find("--number must be >= 2") !=
          std::string::npos);
  REQUIRE(
      run({"-n", "15", "--curves", "0"}).err.find("--curves must be >= 1") !=
      std::string::npos);
  REQUIRE(
      run({"-n", "15", "--rounds", "0"}).err.find("--rounds must be >= 1") !=
      std::string::npos);
  REQUIRE(run({"-n", "15", "--b1", "1"}).err.find("--b1 must be >= 2") !=
          std::string::npos);
  REQUIRE(run({"-n", "xyz"}).err.find("is not a valid number in base dec") !=
          std::string::npos);
  REQUIRE(run({"-n", "0x10", "-b", "dec"})
              .err.find("is not a valid number in base dec") !=
          std::string::npos);
}

TEST_CASE("parse_args: opción b2", "[cli]") {
  REQUIRE_FALSE(run({"-n", "15"}).result.args->options.b2.has_value());
  REQUIRE(run({"-n", "15", "--b2", "0"}).result.args->options.b2 == 0);
  REQUIRE(run({"-n", "15", "--b2", "50000"}).result.args->options.b2 == 50000);
}

TEST_CASE("parse_args: escalado automático y max-level", "[cli]") {
  REQUIRE(run({"-n", "15"}).result.args->options.auto_params);
  REQUIRE(run({"-n", "15"}).result.args->options.max_level == 5);
  REQUIRE_FALSE(
      run({"-n", "15", "--b1", "500"}).result.args->options.auto_params);
  REQUIRE_FALSE(run({"-n", "15", "-c", "7"}).result.args->options.auto_params);
  REQUIRE(
      run({"-n", "15", "--max-level", "3"}).result.args->options.max_level ==
      3);
  REQUIRE(run({"-n", "15", "--max-level", "0"}).result.exit_code == 2);
  REQUIRE(run({"-n", "15", "--max-level", "6"}).result.exit_code == 2);
  REQUIRE(run({"-n", "15"}).result.args->options.threads >= 1);
  REQUIRE(run({"-n", "15", "--threads", "4"}).result.args->options.threads ==
          4);
  REQUIRE(run({"-n", "15", "--threads", "0"}).result.exit_code == 2);
}

TEST_CASE("parse_args: límites de b1 y de longitud de entrada", "[cli]") {
  const auto big_b1 = run({"-n", "15", "--b1", "1000000001"});
  REQUIRE(big_b1.result.exit_code == 2);
  REQUIRE_FALSE(big_b1.result.args.has_value());
  REQUIRE(big_b1.err.find("--b1 must be <= 1000000000") != std::string::npos);
  REQUIRE(run({"-n", "15", "--b1", "1000000000"}).result.args.has_value());

  const std::string too_long(100001, '1');
  const auto long_input = run({"-n", too_long});
  REQUIRE(long_input.result.exit_code == 2);
  REQUIRE_FALSE(long_input.result.args.has_value());
  REQUIRE(long_input.err.find("--number has more than 100000 digits") !=
          std::string::npos);
  REQUIRE(long_input.err.find(too_long.substr(0, 40)) != std::string::npos);
  REQUIRE(long_input.err.size() < 200); // no imprime el número completo

  const std::string at_limit(100000, '1');
  REQUIRE(run({"-n", at_limit}).result.args.has_value());
}

TEST_CASE("parse_args: ayuda sale con 0 y error de uso con 2", "[cli]") {
  const auto help = run({"-h"});
  REQUIRE(help.result.exit_code == 0);
  REQUIRE_FALSE(help.result.args.has_value());
  REQUIRE_FALSE(help.out.empty());
  REQUIRE(help.err.empty());

  const auto bad = run({"-n", "15", "--unknown"});
  REQUIRE(bad.result.exit_code == 2);
  REQUIRE_FALSE(bad.result.args.has_value());
}

TEST_CASE("parse_args F7: límites de curves, threads y b2", "[cli]") {
  const auto many_curves = run({"-n", "15", "--curves", "4000000000"});
  REQUIRE(many_curves.result.exit_code == 2);
  REQUIRE(many_curves.err.find("--curves must be <= 1000000000") !=
          std::string::npos);
  REQUIRE(run({"-n", "15", "--curves", "1000000000"}).result.exit_code == 0);

  const auto many_threads =
      run({"-n", "15", "--threads", "1000000", "-c", "1000000"});
  REQUIRE(many_threads.result.exit_code == 2);
  REQUIRE(many_threads.err.find("--threads must be <= 1024") !=
          std::string::npos);
  REQUIRE(run({"-n", "15", "--threads", "1024"}).result.exit_code == 0);

  const auto huge_b2 = run({"-n", "15", "--b2", "18446744073709551615"});
  REQUIRE(huge_b2.result.exit_code == 2);
  REQUIRE(huge_b2.err.find("--b2 must be <= 1000000000000") !=
          std::string::npos);
  REQUIRE(run({"-n", "15", "--b2", "1000000000000"}).result.exit_code == 0);
}

TEST_CASE("parse_args F7: b2 no mayor que b1 desactivaría stage 2 sin avisar",
          "[cli]") {
  for (const char *b2 : {"1", "500", "1000"}) {
    INFO("b2 = " << b2);
    const auto r = run({"-n", "15", "--b1", "1000", "--b2", b2});
    REQUIRE(r.result.exit_code == 2);
    REQUIRE(r.err.find("--b2 must be 0 (stage 2 off) or greater than --b1") !=
            std::string::npos);
  }
  REQUIRE(run({"-n", "15", "--b1", "1000", "--b2", "1001"}).result.exit_code ==
          0);
  REQUIRE(run({"-n", "15", "--b1", "1000", "--b2", "0"}).result.exit_code ==
          0); // stage 2 off
  // Without an explicit --b1 the bound depends on the auto-scaling level:
  // accepted.
  REQUIRE(run({"-n", "15", "--b2", "500"}).result.exit_code == 0);
}
