#include <gmpxx.h>
#include <sys/wait.h>
#include <unistd.h>

#include <catch2/catch_test_macros.hpp>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#include "support.hpp"

namespace {

struct RunResult {
  int code;
  std::string out;
  std::string err;
};

std::string slurp(const std::string &path) {
  std::ifstream in(path);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

RunResult run(const std::vector<std::string> &args) {
  const std::string dir = "/tmp/opencode/lenstra-it-" + std::to_string(getpid());
  std::filesystem::create_directories(dir);
  const std::string out_path = dir + "/out", err_path = dir + "/err";
  std::string cmd = std::string(LENSTRA_BINARY);
  for (const auto &a : args)
    cmd += " '" + a + "'";
  cmd += " >'" + out_path + "' 2>'" + err_path + "'";
  const int status = std::system(cmd.c_str());
  return {WIFEXITED(status) ? WEXITSTATUS(status) : -1, slurp(out_path), slurp(err_path)};
}

/// Comprueba "N is prime (...)" o que "N = p^e * q  (...)" multiplique a N.
void require_factors_match(const std::string &out, const mpz_class &n) {
  if (out.find(" is prime (") != std::string::npos) {
    REQUIRE(mpz_probab_prime_p(n.get_mpz_t(), 30) != 0);
    return;
  }
  const auto eq = out.find(" = ");
  const auto end = out.find("  (composite", eq);
  REQUIRE(eq != std::string::npos);
  REQUIRE(end != std::string::npos);
  mpz_class product = 1;
  std::size_t pos = eq + 3;
  while (pos < end) {
    const auto sep = out.find(" * ", pos);
    const auto stop = sep < end ? sep : end;
    const std::string term = out.substr(pos, stop - pos);
    const auto caret = term.find('^');
    const mpz_class p(term.substr(0, caret));
    const unsigned long e = caret == std::string::npos ? 1 : std::stoul(term.substr(caret + 1));
    REQUIRE(mpz_probab_prime_p(p.get_mpz_t(), 30) != 0);
    mpz_class pe;
    mpz_pow_ui(pe.get_mpz_t(), p.get_mpz_t(), e);
    product *= pe;
    if (sep >= end)
      break;
    pos = sep + 3;
  }
  REQUIRE(product == n);
}

} // namespace

TEST_CASE("CLI extremo a extremo: casos de la fixture (d)", "[integration]") {
  const auto composite = run({"-n", "561"});
  REQUIRE(composite.code == 0);
  REQUIRE(composite.out == "561 = 3 * 11 * 17  (composite, verified with Miller-Rabin)\n");

  const auto prime = run({"-n", "104729"});
  REQUIRE(prime.code == 0);
  REQUIRE(prime.out == "104729 is prime (Miller-Rabin).\n");

  const auto hexa = run({"-n", "0x10", "-b", "hex"});
  REQUIRE(hexa.code == 0);
  REQUIRE(hexa.out == "0x10 = 0x2^4  (composite, verified with Miller-Rabin)\n");

  const auto json = run({"-n", "561", "--json"});
  REQUIRE(json.code == 0);
  REQUIRE(json.out == "{\"number\": 561, \"prime\": false, \"factors\": {\"3\": 1, "
                      "\"11\": 1, \"17\": 1}, \"b1\": 10000, \"curves\": 100}\n");

  const auto verbose = run({"-n", "15", "--seed", "7", "-v"});
  REQUIRE(verbose.code == 0);
  REQUIRE(verbose.out == "15 = 3 * 5  (composite, verified with Miller-Rabin)\n");

  const auto bad = run({"-n", "1"});
  REQUIRE(bad.code == 2);
  REQUIRE(bad.err.find("--number must be >= 2") != std::string::npos);

  const auto incomplete = run({"-n", "4951760154835678088235319297", "--b1", "2", "--curves", "1"});
  REQUIRE(incomplete.code == 1);
  REQUIRE(incomplete.out ==
          "Could not factorize 4951760154835678088235319297 with b1=2 and 1 curves. "
          "Try larger values.\n");

  const auto incomplete_json =
      run({"-n", "4951760154835678088235319297", "--b1", "2", "--curves", "1", "--json"});
  REQUIRE(incomplete_json.code == 1);
  REQUIRE(incomplete_json.out ==
          "{\"number\": 4951760154835678088235319297, \"factored\": false, \"error\": "
          "\"Could not factorize 4951760154835678088235319297 with b1=2 and 1 curves. "
          "Try larger values.\"}\n");
}

TEST_CASE("CLI extremo a extremo: resultado parcial", "[integration]") {
  const auto text = run({"-n", "14855280464507034264705957891", "--b1", "2", "--curves", "1"});
  REQUIRE(text.code == 1);
  REQUIRE(text.out.find(" = 3 * [C28]  (incomplete: unfactored composite "
                        "4951760154835678088235319297)") != std::string::npos);

  const auto json =
      run({"-n", "14855280464507034264705957891", "--b1", "2", "--curves", "1", "--json"});
  REQUIRE(json.code == 1);
  REQUIRE(json.out.find("\"factored\": false") != std::string::npos);
  REQUIRE(json.out.find("\"factors\": {\"3\": 1}") != std::string::npos);
  REQUIRE(json.out.find("\"unfactored\": [\"4951760154835678088235319297\"]") != std::string::npos);
}

TEST_CASE("CLI extremo a extremo: verbose no contamina el JSON", "[integration]") {
  const auto json = run({"-n", "4951760154835678088235319297", "--b1", "2", "--curves", "1",
                         "--seed", "1", "--json", "-v"});
  REQUIRE(json.code == 1);
  REQUIRE(json.out.rfind("{\"number\":", 0) == 0);
  REQUIRE(json.out.find("\"factored\": false") != std::string::npos);
  REQUIRE(json.out.find('\n') == json.out.size() - 1);
  REQUIRE(json.out.find("\n{") == std::string::npos);
  REQUIRE(json.err.find("Curve 0. b1=2.") != std::string::npos);

  const auto trial = run({"-n", "15", "-v"});
  REQUIRE(trial.code == 0);
  REQUIRE(trial.out == "15 = 3 * 5  (composite, verified with Miller-Rabin)\n");
  REQUIRE(trial.err.find("Found factor 3 by trial division") != std::string::npos);
}

TEST_CASE("CLI extremo a extremo: factores de la fixture (a)", "[integration][fixtures]") {
  int checked = 0;
  for (const auto &row : support::read_tsv("factorization.tsv")) {
    if (row[3] != "ok")
      continue;
    const mpz_class n(row[1]);
    const auto got = run({"-n", n.get_str()});
    INFO("n = " << n);
    REQUIRE(got.code == 0);
    require_factors_match(got.out, n);
    if (++checked == 40)
      break;
  }
  REQUIRE(checked == 40);
}
