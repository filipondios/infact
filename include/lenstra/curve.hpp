#pragma once
// Affine short-Weierstrass curve y^2 = x^3 + a*x + b over Z/nZ (T1.2).
// Reference implementation of the Python port; T3.4 adds Montgomery curves
// in montgomery.hpp and keeps this one only as a test oracle.
#include <string>
#include <variant>

#include <gmpxx.h>

#include "lenstra/rng.hpp"

namespace lenstra {

struct Point {
  mpz_class x;
  mpz_class y;
  bool inf = false;
  static Point infinity() { return Point{0, 0, true}; }
};

/// The modular inverse does not exist: `denominator` shares a factor with n.
struct NotInvertible {
  mpz_class denominator;
};

using PointResult = std::variant<Point, NotInvertible>;

class Curve {
 public:
  Curve(mpz_class modulus, mpz_class a, mpz_class b);

  /// Random non-singular curve (port of Python's Curve(modulo)).
  static Curve random(const mpz_class& modulus, Rng& rng);

  /// Pick (x, y) and derive b so that the point lies on the curve (mutates b).
  Point generate_point(Rng& rng);

  /// Results are always reduced to [0, n) (mpz_mod, not operator%).
  PointResult add(const Point& p, const Point& q) const;
  /// Double-and-add, right to left, as in the original.
  PointResult mul(const Point& p, const mpz_class& k) const;

  bool contains(const Point& p) const;  // satisfies the curve equation
  bool non_singular() const;            // 4a^3 + 27b^2 != 0 (mod n)

  const mpz_class& modulus() const noexcept { return n_; }
  const mpz_class& a() const noexcept { return a_; }
  const mpz_class& b() const noexcept { return b_; }

  /// Verbose-log description: "curve y^2 = x^3 + ax + b where\na = 0x..\nb = 0x..\n".
  std::string describe() const;

 private:
  mpz_class n_, a_, b_;
};

/// "(0x.., 0x..)" or "inf".
std::string to_string(const Point& p);

}  // namespace lenstra
