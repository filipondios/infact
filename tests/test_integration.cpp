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
  const std::string dir = (std::filesystem::temp_directory_path() /
                           ("lenstra-it-" + std::to_string(getpid())))
                              .string();
  std::filesystem::create_directories(dir);
  const std::string out_path = dir + "/out", err_path = dir + "/err";
  std::string cmd = std::string(LENSTRA_BINARY);
  for (const auto &a : args)
    cmd += " '" + a + "'";
  cmd += " >'" + out_path + "' 2>'" + err_path + "'";
  const int status = std::system(cmd.c_str());
  RunResult result{WIFEXITED(status) ? WEXITSTATUS(status) : -1,
                   slurp(out_path), slurp(err_path)};
  std::filesystem::remove_all(dir);
  return result;
}

} // namespace

TEST_CASE("CLI extremo a extremo: casos de la CLI", "[integration]") {
  const auto composite = run({"-n", "561"});
  REQUIRE(composite.code == 0);
  REQUIRE(composite.out ==
          "561 = 3 * 11 * 17  (composite, verified with Miller-Rabin)\n");

  const auto prime = run({"-n", "104729"});
  REQUIRE(prime.code == 0);
  REQUIRE(prime.out == "104729 is prime (Miller-Rabin).\n");

  const auto hexa = run({"-n", "0x10", "-b", "hex"});
  REQUIRE(hexa.code == 0);
  REQUIRE(hexa.out ==
          "0x10 = 0x2^4  (composite, verified with Miller-Rabin)\n");

  const auto json = run({"-n", "561", "--json"});
  REQUIRE(json.code == 0);
  // Trial division found everything: no ECM bounds and no unused default b1 /
  // curves.
  REQUIRE(json.out ==
          "{\"number\": 561, \"prime\": false, \"factors\": {\"3\": 1, "
          "\"11\": 1, \"17\": 1}}\n");

  const auto verbose = run({"-n", "15", "--seed", "7", "-v"});
  REQUIRE(verbose.code == 0);
  REQUIRE(verbose.out ==
          "15 = 3 * 5  (composite, verified with Miller-Rabin)\n");

  const auto bad = run({"-n", "1"});
  REQUIRE(bad.code == 2);
  REQUIRE(bad.err.find("--number must be >= 2") != std::string::npos);

  const auto incomplete =
      run({"-n", "154746895980566971744963", "--b1", "2", "--curves", "1"});
  REQUIRE(incomplete.code == 1);
  REQUIRE(
      incomplete.out ==
      "Could not factorize 154746895980566971744963 with b1=2 and 1 curves. "
      "Try larger values.\n");

  const auto incomplete_json = run({"-n", "154746895980566971744963", "--b1",
                                    "2", "--curves", "1", "--json"});
  REQUIRE(incomplete_json.code == 1);
  REQUIRE(
      incomplete_json.out ==
      "{\"number\": 154746895980566971744963, \"factored\": false, \"error\": "
      "\"Could not factorize 154746895980566971744963 with b1=2 and 1 curves. "
      "Try larger values.\"}\n");
}

TEST_CASE("CLI extremo a extremo: resultado parcial", "[integration]") {
  const auto text =
      run({"-n", "464240687941700915234889", "--b1", "2", "--curves", "1"});
  REQUIRE(text.code == 1);
  REQUIRE(text.out.find(" = 3 * [C24]  (incomplete: unfactored composite "
                        "154746895980566971744963)") != std::string::npos);

  const auto json = run({"-n", "464240687941700915234889", "--b1", "2",
                         "--curves", "1", "--json"});
  REQUIRE(json.code == 1);
  REQUIRE(json.out.find("\"factored\": false") != std::string::npos);
  REQUIRE(json.out.find("\"factors\": {\"3\": 1}") != std::string::npos);
  REQUIRE(json.out.find("\"unfactored\": [\"154746895980566971744963\"]") !=
          std::string::npos);
}

TEST_CASE("CLI extremo a extremo: compuesto irreducible repetido no es un "
          "fallo interno",
          "[integration]") {
  const auto repeated =
      run({"-n", "23946601815620414395683098356857066389115871369", "--b1", "2",
           "--curves", "1"});
  REQUIRE(repeated.code == 1);
  REQUIRE(repeated.err.find("internal error") == std::string::npos);
}

TEST_CASE("CLI extremo a extremo: potencia perfecta en un nivel alto",
          "[integration]") {
  const auto result =
      run({"-n",
           "10000000000000793000247380000000019617235529921610000121322783673",
           "--seed", "1", "--max-level", "3"});
  REQUIRE(result.code == 0);
  REQUIRE(result.out.find("10000000000000793 * 1000000000000000000012369^2") !=
          std::string::npos);
}

TEST_CASE("CLI extremo a extremo: parámetros informados en modo automático",
          "[integration]") {
  const auto small = run({"-n", "21", "--json"});
  REQUIRE(small.code == 0);
  REQUIRE(small.out.find("factor_bounds") == std::string::npos);
  REQUIRE(small.out.find("\"b1\"") == std::string::npos);

  // 2^128+1 needs ECM; with --max-level 1 the failure quotes level 1: B1=2000,
  // 30 curves.
  const auto level1 = run({"-n", "340282366920938463463374607431768211457",
                           "--max-level", "1", "--b2", "0", "--seed", "1"});
  REQUIRE(level1.code == 1);
  REQUIRE(level1.out.find("with b1=2000 and 30 curves.") != std::string::npos);

  // A prime factor found by ECM does carry the bounds that found it.
  const auto ecm = run({"-n", "340282366920938463463374607431768211457", "--b2",
                        "0", "--seed", "1", "--json"});
  REQUIRE(ecm.code == 0);
  REQUIRE(ecm.out.find("\"59649589127497217\": [11000, 0]") !=
          std::string::npos);
}

TEST_CASE("CLI extremo a extremo: resultado parcial sin primos",
          "[integration]") {
  // n = c^2 with c composite: two equal cofactors and no prime at all.
  const auto text =
      run({"-n", "23946601815620414395683098356857066389115871369", "--b1", "2",
           "--curves", "1"});
  REQUIRE(text.code == 1);
  REQUIRE(text.out.find("unfactored composites 154746895980566971744963^2") !=
          std::string::npos);
  const auto json =
      run({"-n", "23946601815620414395683098356857066389115871369", "--b1", "2",
           "--curves", "1", "--json"});
  REQUIRE(json.out.find("\"unfactored\": [\"154746895980566971744963\", "
                        "\"154746895980566971744963\"]") != std::string::npos);
}

TEST_CASE("CLI extremo a extremo: verbose no contamina el JSON",
          "[integration]") {
  const auto json = run({"-n", "154746895980566971744963", "--b1", "2",
                         "--curves", "1", "--seed", "1", "--json", "-v"});
  REQUIRE(json.code == 1);
  REQUIRE(json.out.rfind("{\"number\":", 0) == 0);
  REQUIRE(json.out.find("\"factored\": false") != std::string::npos);
  REQUIRE(json.out.find('\n') == json.out.size() - 1);
  REQUIRE(json.out.find("\n{") == std::string::npos);
  REQUIRE(json.err.find("Curve 0. b1=2.") != std::string::npos);

  const auto trial = run({"-n", "15", "-v"});
  REQUIRE(trial.code == 0);
  REQUIRE(trial.out == "15 = 3 * 5  (composite, verified with Miller-Rabin)\n");
  REQUIRE(trial.err.find("Found 2 small factor(s) by trial division") !=
          std::string::npos);
}
