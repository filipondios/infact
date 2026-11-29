#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>
#include <initializer_list>
#include <utility>

#include "lenstra/format.hpp"

using namespace lenstra;

namespace {

Factors
factors(std::initializer_list<std::pair<const char *, unsigned>> entries) {
  Factors out;
  for (const auto &[p, e] : entries)
    out.emplace(mpz_class(p), e);
  return out;
}

Options options(unsigned long b1 = 10000, unsigned curves = 100) {
  Options o;
  o.b1 = b1;
  o.curves = curves;
  return o;
}

Options fixed_options() {
  Options o = options();
  o.auto_params = false; // b1 / curves are the user's real budget
  return o;
}

Result
with_primes(std::initializer_list<std::pair<const char *, unsigned>> entries) {
  Result r;
  r.primes = factors(entries);
  return r;
}

} // namespace

TEST_CASE("format_number: prefijo y minúsculas", "[format]") {
  const mpz_class n("255");
  REQUIRE(format_number(n, Base::Dec) == "255");
  REQUIRE(format_number(n, Base::Bin) == "0b11111111");
  REQUIRE(format_number(n, Base::Oct) == "0o377");
  REQUIRE(format_number(n, Base::Hex) == "0xff");
  REQUIRE(format_number(mpz_class(0), Base::Hex) == "0x0");
  REQUIRE(format_number(mpz_class("104729"), Base::Dec) == "104729");
}

TEST_CASE("format_result: primo y compuesto", "[format]") {
  REQUIRE(format_result(mpz_class(104729), factors({{"104729", 1}}),
                        Base::Dec) == "104729 is prime (Miller-Rabin).");
  REQUIRE(format_result(mpz_class(561),
                        factors({{"3", 1}, {"11", 1}, {"17", 1}}), Base::Dec) ==
          "561 = 3 * 11 * 17  (composite, verified with Miller-Rabin)");
  REQUIRE(
      format_result(mpz_class(12), factors({{"2", 2}, {"3", 1}}), Base::Dec) ==
      "12 = 2^2 * 3  (composite, verified with Miller-Rabin)");
  REQUIRE(format_result(mpz_class(16), factors({{"2", 4}}), Base::Hex) ==
          "0x10 = 0x2^4  (composite, verified with Miller-Rabin)");
}

TEST_CASE("format_failure: mensaje de fallo", "[format]") {
  Result failed;
  failed.unfactored.push_back(mpz_class("154746895980566971744963"));
  REQUIRE(
      format_failure(mpz_class("154746895980566971744963"), failed,
                     options(2, 1), Base::Dec) ==
      "Could not factorize 154746895980566971744963 with b1=2 and 1 curves. "
      "Try larger values.");
  failed.unfactored.clear();
  failed.unfactored.push_back(mpz_class(16));
  REQUIRE(
      format_failure(mpz_class(16), failed, options(500, 7), Base::Hex) ==
      "Could not factorize 0x10 with b1=500 and 7 curves. Try larger values.");

  failed.primes.emplace(mpz_class(3), 1);
  failed.unfactored.clear();
  failed.unfactored.push_back(mpz_class("154746895980566971744963"));
  const std::string partial = format_failure(
      mpz_class("464240687941700915234889"), failed, options(2, 1), Base::Dec);
  REQUIRE(partial.find("464240687941700915234889 = 3 * [C24]  (incomplete: "
                       "unfactored composite 154746895980566971744963)") == 0);
}

TEST_CASE("json_success: orden de campos y enteros de precisión arbitraria",
          "[format]") {
  REQUIRE(
      json_success(mpz_class(561),
                   with_primes({{"3", 1}, {"11", 1}, {"17", 1}}),
                   fixed_options()) ==
      "{\"number\": 561, \"prime\": false, \"factors\": {\"3\": 1, \"11\": 1, "
      "\"17\": 1}, \"b1\": 10000, \"curves\": 100}");
  REQUIRE(json_success(mpz_class(104729), with_primes({{"104729", 1}}),
                       fixed_options()) ==
          "{\"number\": 104729, \"prime\": true, \"factors\": {\"104729\": 1}, "
          "\"b1\": 10000, \"curves\": 100}");

  const std::string big(5000, '1');
  const std::string got = json_success(
      mpz_class(big), with_primes({{big.c_str(), 1}}), fixed_options());
  REQUIRE(got.find("{\"number\": " + big +
                   ", \"prime\": true, \"factors\": {\"" + big + "\": 1}") ==
          0);
}

TEST_CASE("json_failure: escapa comillas y saltos de línea", "[format]") {
  Result failed;
  failed.unfactored.push_back(mpz_class(15));
  REQUIRE(json_failure(mpz_class(15), "bad \"input\"\n", failed) ==
          "{\"number\": 15, \"factored\": false, \"error\": \"bad "
          "\\\"input\\\"\\n\"}");

  failed.primes.emplace(mpz_class(3), 1);
  failed.unfactored.clear();
  failed.unfactored.push_back(mpz_class("154746895980566971744963"));
  const std::string partial =
      json_failure(mpz_class("464240687941700915234889"), "incomplete", failed);
  REQUIRE(partial ==
          "{\"number\": 464240687941700915234889, \"factored\": false, "
          "\"error\": \"incomplete\", \"factors\": {\"3\": 1}, "
          "\"unfactored\": [\"154746895980566971744963\"]}");
}

TEST_CASE("F5: un resultado parcial sin primos se muestra si los cofactores no "
          "son {n}",
          "[format]") {
  Result failed;
  failed.unfactored = {mpz_class(91), mpz_class(187)};
  const mpz_class n = 91 * 187;

  const std::string text = format_failure(n, failed, options(2, 1), Base::Dec);
  REQUIRE(text ==
          "17017 = [C2] * [C3]  (incomplete: unfactored composites 91, 187) "
          "with b1=2 and 1 curves. Try larger values.");

  // Cofactors are written in the chosen base.
  REQUIRE(format_failure(n, failed, options(2, 1), Base::Hex)
              .find("0x4279 = [C2] * [C3]  "
                    "(incomplete: unfactored "
                    "composites 0x5b, 0xbb)") == 0);

  REQUIRE(json_failure(n, "incomplete", failed) ==
          "{\"number\": 17017, \"factored\": false, \"error\": \"incomplete\", "
          "\"factors\": {}, \"unfactored\": [\"91\", \"187\"]}");
}

TEST_CASE("F5: un cofactor repetido se agrupa en el mensaje", "[format]") {
  Result failed;
  failed.unfactored = {mpz_class(91), mpz_class(91)};
  const std::string text =
      format_failure(mpz_class(8281), failed, options(2, 1), Base::Dec);
  REQUIRE(text.find(
              "8281 = [C2] * [C2]  (incomplete: unfactored composites 91^2)") ==
          0);
}

TEST_CASE("F5: con un único cofactor igual a n se mantiene el mensaje corto",
          "[format]") {
  Result failed;
  failed.unfactored = {mpz_class(91)};
  REQUIRE(format_failure(mpz_class(91), failed, options(2, 1), Base::Dec) ==
          "Could not factorize 91 with b1=2 and 1 curves. Try larger values.");
  REQUIRE(json_failure(mpz_class(91), "x", failed) ==
          "{\"number\": 91, \"factored\": false, \"error\": \"x\"}");
}

TEST_CASE(
    "F6: el modo automático solo atribuye cotas a los primos hallados por ECM",
    "[format]") {
  Result result = with_primes({{"3", 1}, {"11", 1}, {"1000003", 1}});
  result.origins[mpz_class(3)] = {Method::TrialDivision, 0, 0, 0};
  result.origins[mpz_class(11)] = {Method::Rho, 0, 0, 0};
  result.origins[mpz_class(1000003)] = {Method::Ecm, 11000, 1100000, 100};
  const std::string json = json_success(mpz_class(33000099), result, options());
  REQUIRE(
      json ==
      "{\"number\": 33000099, \"prime\": false, \"factors\": {\"3\": 1, "
      "\"11\": 1, "
      "\"1000003\": 1}, \"factor_bounds\": {\"1000003\": [11000, 1100000]}}");

  // Nothing came from ECM: neither factor_bounds nor the unused default b1 /
  // curves.
  Result small = with_primes({{"3", 1}, {"7", 1}});
  small.origins[mpz_class(3)] = {Method::TrialDivision, 0, 0, 0};
  small.origins[mpz_class(7)] = {Method::TrialDivision, 0, 0, 0};
  REQUIRE(
      json_success(mpz_class(21), small, options()) ==
      "{\"number\": 21, \"prime\": false, \"factors\": {\"3\": 1, \"7\": 1}}");
}

TEST_CASE(
    "F6: el fallo informa de los parámetros del último ECM realmente ejecutado",
    "[format]") {
  Result failed;
  failed.unfactored = {mpz_class(91)};
  failed.last_ecm = EcmParams{2000, 200000, 30};
  REQUIRE(
      format_failure(mpz_class(91), failed, options(), Base::Dec) ==
      "Could not factorize 91 with b1=2000 and 30 curves. Try larger values.");
}
