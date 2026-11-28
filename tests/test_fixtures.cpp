// Sanity checks of the reference fixtures themselves (T0.3): they must be
// self-consistent and independent of the (still stubbed) library.
#include <string>

#include "support.hpp"

using support::read_tsv;

TEST_CASE("factorization fixtures: product == n and all factors prime", "[fixtures]") {
  const auto rows = read_tsv("factorization.tsv");
  REQUIRE(rows.size() >= 2000);
  for (const auto& r : rows) {
    REQUIRE(r.size() == 4);
    const mpz_class n(r[1]);
    mpz_class product = 1;
    std::stringstream ss(r[2]);
    std::string term;
    while (std::getline(ss, term, ',')) {
      const auto caret = term.find('^');
      REQUIRE(caret != std::string::npos);
      const mpz_class p(term.substr(0, caret));
      unsigned long e = std::stoul(term.substr(caret + 1));
      REQUIRE(mpz_probab_prime_p(p.get_mpz_t(), 30) != 0);
      mpz_class pe;
      mpz_pow_ui(pe.get_mpz_t(), p.get_mpz_t(), e);
      product *= pe;
    }
    INFO("n = " << n);
    REQUIRE(product == n);
  }
}

TEST_CASE("primality fixtures agree with GMP", "[fixtures]") {
  const auto rows = read_tsv("primality.tsv");
  REQUIRE(rows.size() >= 500);
  for (const auto& r : rows) {
    REQUIRE(r.size() == 3);
    const mpz_class n(r[1]);
    INFO("n = " << n);
    REQUIRE((mpz_probab_prime_p(n.get_mpz_t(), 40) != 0) == (r[2] == "1"));
  }
}

TEST_CASE("curve fixtures: points lie on the curve", "[fixtures]") {
  const auto rows = read_tsv("curve_ops.tsv");
  REQUIRE(rows.size() >= 500);
  auto on_curve = [](const std::string& pt, const mpz_class& p, const mpz_class& a,
                     const mpz_class& b) {
    if (pt == "O") return true;
    const auto comma = pt.find(',');
    const mpz_class x(pt.substr(0, comma)), y(pt.substr(comma + 1));
    mpz_class lhs = (y * y) % p;
    mpz_class rhs = (x * x * x + a * x + b) % p;
    return lhs == rhs;
  };
  for (const auto& r : rows) {
    REQUIRE(r.size() == 7);
    const mpz_class p(r[1]), a(r[2]), b(r[3]);
    REQUIRE(mpz_probab_prime_p(p.get_mpz_t(), 30) != 0);
    REQUIRE(on_curve(r[4], p, a, b));
    if (r[0] == "add") REQUIRE(on_curve(r[5], p, a, b));
    REQUIRE(on_curve(r[6], p, a, b));
  }
}
