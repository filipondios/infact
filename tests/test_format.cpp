#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>
#include <initializer_list>
#include <utility>

#include "lenstra/format.hpp"

using namespace lenstra;

namespace {

Factors factors(std::initializer_list<std::pair<const char *, unsigned>> entries) {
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
  REQUIRE(format_result(mpz_class(104729), factors({{"104729", 1}}), Base::Dec) ==
          "104729 is prime (Miller-Rabin).");
  REQUIRE(format_result(mpz_class(561), factors({{"3", 1}, {"11", 1}, {"17", 1}}), Base::Dec) ==
          "561 = 3 * 11 * 17  (composite, verified with Miller-Rabin)");
  REQUIRE(format_result(mpz_class(12), factors({{"2", 2}, {"3", 1}}), Base::Dec) ==
          "12 = 2^2 * 3  (composite, verified with Miller-Rabin)");
  REQUIRE(format_result(mpz_class(16), factors({{"2", 4}}), Base::Hex) ==
          "0x10 = 0x2^4  (composite, verified with Miller-Rabin)");
}

TEST_CASE("format_failure: mensaje de Python", "[format]") {
  Result failed;
  failed.unfactored.push_back(mpz_class("4951760154835678088235319297"));
  REQUIRE(
      format_failure(mpz_class("4951760154835678088235319297"), failed, options(2, 1), Base::Dec) ==
      "Could not factorize 4951760154835678088235319297 with b1=2 and 1 curves. "
      "Try larger values.");
  failed.unfactored.clear();
  failed.unfactored.push_back(mpz_class(16));
  REQUIRE(format_failure(mpz_class(16), failed, options(500, 7), Base::Hex) ==
          "Could not factorize 0x10 with b1=500 and 7 curves. Try larger values.");

  failed.primes.emplace(mpz_class(3), 1);
  failed.unfactored.clear();
  failed.unfactored.push_back(mpz_class("4951760154835678088235319297"));
  const std::string partial =
      format_failure(mpz_class("14855280464507034264705957891"), failed, options(2, 1), Base::Dec);
  REQUIRE(partial.find("14855280464507034264705957891 = 3 * [C28]  (incomplete: "
                       "unfactored composite 4951760154835678088235319297)") == 0);
}

TEST_CASE("json_success: orden de campos y enteros de precisión arbitraria", "[format]") {
  REQUIRE(json_success(mpz_class(561), factors({{"3", 1}, {"11", 1}, {"17", 1}}), options()) ==
          "{\"number\": 561, \"prime\": false, \"factors\": {\"3\": 1, \"11\": 1, "
          "\"17\": 1}, \"b1\": 10000, \"curves\": 100}");
  REQUIRE(json_success(mpz_class(104729), factors({{"104729", 1}}), options()) ==
          "{\"number\": 104729, \"prime\": true, \"factors\": {\"104729\": 1}, "
          "\"b1\": 10000, \"curves\": 100}");

  const std::string big(5000, '1');
  const std::string got = json_success(mpz_class(big), factors({{big.c_str(), 1}}), options());
  REQUIRE(got.find("{\"number\": " + big + ", \"prime\": true, \"factors\": {\"" + big +
                   "\": 1}") == 0);
}

TEST_CASE("json_failure: escapa comillas y saltos de línea", "[format]") {
  Result failed;
  failed.unfactored.push_back(mpz_class(15));
  REQUIRE(json_failure(mpz_class(15), "bad \"input\"\n", failed) ==
          "{\"number\": 15, \"factored\": false, \"error\": \"bad \\\"input\\\"\\n\"}");

  failed.primes.emplace(mpz_class(3), 1);
  failed.unfactored.clear();
  failed.unfactored.push_back(mpz_class("4951760154835678088235319297"));
  const std::string partial =
      json_failure(mpz_class("14855280464507034264705957891"), "incomplete", failed);
  REQUIRE(partial == "{\"number\": 14855280464507034264705957891, \"factored\": false, "
                     "\"error\": \"incomplete\", \"factors\": {\"3\": 1}, "
                     "\"unfactored\": [\"4951760154835678088235319297\"]}");
}
