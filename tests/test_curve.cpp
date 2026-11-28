#include <gmpxx.h>

#include <catch2/catch_test_macros.hpp>
#include <variant>

#include "lenstra/curve.hpp"
#include "lenstra/rng.hpp"
#include "support.hpp"

using namespace lenstra;

namespace {

Point P(long x, long y) { return Point{x, y, false}; }

Point must_point(const PointResult &r) {
  const auto *p = std::get_if<Point>(&r);
  REQUIRE(p != nullptr);
  return *p;
}

void require_point(const PointResult &r, long x, long y) {
  const Point p = must_point(r);
  REQUIRE_FALSE(p.inf);
  REQUIRE(p.x == x);
  REQUIRE(p.y == y);
}

void require_infinity(const PointResult &r) { REQUIRE(must_point(r).inf); }

Point parse_point(const std::string &s) {
  if (s == "O")
    return Point::infinity();
  const auto comma = s.find(',');
  return Point{mpz_class(s.substr(0, comma)), mpz_class(s.substr(comma + 1)), false};
}

} // namespace

// Vectors ported from the original test_curve.py.
TEST_CASE("Curve::add", "[curve]") {
  const Curve c(97, 0, 7);
  const Point p = P(17, 19);

  require_point(c.add(p, Point::infinity()), 17, 19); // identity
  require_point(c.add(Point::infinity(), p), 17, 19);
  require_point(c.add(p, p), 95, 75);         // doubling
  require_point(c.add(p, P(27, 22)), 56, 76); // different points
  require_infinity(c.add(p, P(17, 78)));      // p + (-p)
}

TEST_CASE("Curve::mul", "[curve]") {
  require_point(Curve(107, 0, 7).mul(P(72, 57), 101), 99, 43);
  require_point(Curve(37, 0, 7).mul(P(16, 25), 69), 24, 20);
  require_infinity(Curve(41, 0, 7).mul(P(32, 37), 1218));
  require_point(Curve(71, 486662, 1).mul(P(56, 18), 3218), 38, 42);
  require_infinity(Curve(97, 486662, 1).mul(P(27, 21), 5022));
}

TEST_CASE("Curve::mul edge scalars", "[curve]") {
  const Curve c(97, 0, 7);
  require_infinity(c.mul(P(17, 19), 0));
  require_infinity(c.mul(P(17, 19), -3));
  require_point(c.mul(P(17, 19), 1), 17, 19);
  require_point(c.mul(P(17, 19), 2), 95, 75);
}

TEST_CASE("Curve::add reports a non-invertible denominator", "[curve]") {
  const Curve c(15, 0, 1);
  const auto r = c.add(P(1, 2), P(4, 5)); // x1 - x2 = -3, gcd(3, 15) = 3
  const auto *bad = std::get_if<NotInvertible>(&r);
  REQUIRE(bad != nullptr);
  REQUIRE(gcd(bad->denominator, mpz_class(15)) == 3);
}

TEST_CASE("equal x with different y exposes a factor instead of doubling", "[curve]") {
  const Curve c(91, 0, 1);
  const auto r = c.add(P(2, 1), P(2, 27));
  const auto *bad = std::get_if<NotInvertible>(&r);
  REQUIRE(bad != nullptr);
  REQUIRE(gcd(bad->denominator, mpz_class(91)) == 13); // gcd(26, 91)
}

TEST_CASE("singular discriminant reveals a factor before multiplying points", "[curve]") {
  REQUIRE(Curve(91, 0, 7).singular_factor() == 7);               // gcd(27*7^2, 91) = 7
  REQUIRE_FALSE(Curve(91, 0, 91).singular_factor().has_value()); // gcd == n: retry
  REQUIRE_FALSE(Curve(97, 0, 7).singular_factor().has_value());  // gcd == 1
}

TEST_CASE("generated points satisfy the curve equation", "[curve]") {
  Rng rng(mpz_class(42));
  for (unsigned long n : {101ul, 1009ul, 4294967291ul}) {
    Curve c = Curve::random(n, rng);
    for (int i = 0; i < 20; ++i) {
      const Point p = c.generate_point(rng);
      REQUIRE(c.contains(p));
      REQUIRE(c.non_singular());
      REQUIRE(p.x >= 0);
      REQUIRE(p.x < n);
      REQUIRE(p.y >= 0);
      REQUIRE(p.y < n);
    }
  }
}

TEST_CASE("Curve::random works for tiny and huge moduli", "[curve]") {
  Rng rng(mpz_class(1));
  for (unsigned long n : {2ul, 3ul, 4ul, 15ul}) {
    Curve c = Curve::random(n, rng);
    REQUIRE(c.non_singular());
    (void)c.generate_point(rng);
  }
  mpz_class big = mpz_class(1) << 2048; // far beyond double range
  big += 1;
  Curve c = Curve::random(big, rng);
  REQUIRE(c.contains(c.generate_point(rng)));
}

TEST_CASE("results are reduced modulo n", "[curve]") {
  Rng rng(mpz_class(5));
  const mpz_class n("1000000007");
  Curve c = Curve::random(n, rng);
  const Point p = c.generate_point(rng);
  const Point r = must_point(c.mul(p, mpz_class("123456789123456789")));
  if (!r.inf) {
    REQUIRE(r.x >= 0);
    REQUIRE(r.x < n);
    REQUIRE(r.y >= 0);
    REQUIRE(r.y < n);
    REQUIRE(c.contains(r));
  }
}

TEST_CASE("formatting", "[curve]") {
  REQUIRE(to_string(P(255, 16)) == "(0xff, 0x10)");
  REQUIRE(to_string(Point::infinity()) == "inf");
  REQUIRE(Curve(97, 255, 7).describe() == "curve y^2 = x^3 + ax + b where\na = 0xff\nb = 0x7\n");
}

TEST_CASE("curve fixtures: add and mul match the Python reference", "[curve][fixtures]") {
  const auto rows = support::read_tsv("curve_ops.tsv");
  REQUIRE(rows.size() >= 500);
  for (const auto &r : rows) {
    const Curve c{mpz_class(r[1]), mpz_class(r[2]), mpz_class(r[3])};
    const Point p = parse_point(r[4]);
    const Point expected = parse_point(r[6]);
    PointResult got = (r[0] == "add") ? c.add(p, parse_point(r[5])) : c.mul(p, mpz_class(r[5]));
    INFO(r[0] << " mod " << r[1] << " a=" << r[2] << " b=" << r[3] << " P=" << r[4]);
    const Point g = must_point(got);
    REQUIRE(g.inf == expected.inf);
    if (!expected.inf) {
      REQUIRE(g.x == expected.x);
      REQUIRE(g.y == expected.y);
    }
  }
}
