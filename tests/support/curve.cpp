#include "lenstra/curve.hpp"

#include <utility>

namespace lenstra {

namespace {

// Temporaries reused across the additions of one scalar multiplication.
struct Scratch {
  mpz_class num, den, inv, slope, x3, y3, t;
};

// r = p + q. On a non-invertible denominator returns false and sets `bad`.
// r may alias p or q.
bool add_into(Point &r, const Point &p, const Point &q, const mpz_class &n,
              const mpz_class &a, Scratch &s, mpz_class &bad) {
  if (p.inf) {
    if (&r != &q)
      r = q;
    return true;
  }
  if (q.inf) {
    if (&r != &p)
      r = p;
    return true;
  }

  mpz_sub(s.den.get_mpz_t(), p.x.get_mpz_t(), q.x.get_mpz_t());
  mpz_mod(s.den.get_mpz_t(), s.den.get_mpz_t(), n.get_mpz_t());
  if (s.den != 0) {
    // Different x: slope = (py - qy) / (px - qx)
    mpz_sub(s.num.get_mpz_t(), p.y.get_mpz_t(), q.y.get_mpz_t());
  } else {
    mpz_add(s.t.get_mpz_t(), p.y.get_mpz_t(), q.y.get_mpz_t());
    mpz_mod(s.t.get_mpz_t(), s.t.get_mpz_t(), n.get_mpz_t());
    if (s.t == 0) {
      r = Point::infinity();
      return true;
    } // p + (-p)
    mpz_sub(s.t.get_mpz_t(), p.y.get_mpz_t(), q.y.get_mpz_t());
    mpz_mod(s.t.get_mpz_t(), s.t.get_mpz_t(), n.get_mpz_t());
    if (s.t != 0) {
      // x1 == x2 but y1 != +-y2: the missing inverse is py - qy, whose gcd
      // with n may be a factor. Doubling here would lose it.
      bad = p.y - q.y;
      return false;
    }
    // Same point: slope = (3x^2 + a) / (2y)
    mpz_mul(s.num.get_mpz_t(), p.x.get_mpz_t(), p.x.get_mpz_t());
    mpz_mul_ui(s.num.get_mpz_t(), s.num.get_mpz_t(), 3);
    mpz_add(s.num.get_mpz_t(), s.num.get_mpz_t(), a.get_mpz_t());
    mpz_mul_2exp(s.den.get_mpz_t(), p.y.get_mpz_t(), 1);
    mpz_mod(s.den.get_mpz_t(), s.den.get_mpz_t(), n.get_mpz_t());
  }

  if (mpz_invert(s.inv.get_mpz_t(), s.den.get_mpz_t(), n.get_mpz_t()) == 0) {
    bad = s.den;
    return false;
  }
  mpz_mul(s.slope.get_mpz_t(), s.num.get_mpz_t(), s.inv.get_mpz_t());
  mpz_mod(s.slope.get_mpz_t(), s.slope.get_mpz_t(), n.get_mpz_t());

  // x3 = slope^2 - px - qx
  mpz_mul(s.x3.get_mpz_t(), s.slope.get_mpz_t(), s.slope.get_mpz_t());
  mpz_sub(s.x3.get_mpz_t(), s.x3.get_mpz_t(), p.x.get_mpz_t());
  mpz_sub(s.x3.get_mpz_t(), s.x3.get_mpz_t(), q.x.get_mpz_t());
  mpz_mod(s.x3.get_mpz_t(), s.x3.get_mpz_t(), n.get_mpz_t());
  // y3 = slope * (px - x3) - py
  mpz_sub(s.y3.get_mpz_t(), p.x.get_mpz_t(), s.x3.get_mpz_t());
  mpz_mul(s.y3.get_mpz_t(), s.y3.get_mpz_t(), s.slope.get_mpz_t());
  mpz_sub(s.y3.get_mpz_t(), s.y3.get_mpz_t(), p.y.get_mpz_t());
  mpz_mod(s.y3.get_mpz_t(), s.y3.get_mpz_t(), n.get_mpz_t());

  r.inf = false;
  mpz_swap(r.x.get_mpz_t(), s.x3.get_mpz_t());
  mpz_swap(r.y.get_mpz_t(), s.y3.get_mpz_t());
  return true;
}

std::string hex(const mpz_class &v) { return "0x" + v.get_str(16); }

} // namespace

Curve::Curve(mpz_class modulus, mpz_class a, mpz_class b)
    : n_(std::move(modulus)), a_(std::move(a)), b_(std::move(b)) {}

Curve Curve::random(const mpz_class &modulus, Rng &rng) {
  // Precondition: modulus >= 2. Same draw as the original (a in [1, n-1],
  // b in [0, isqrt(n-1)]) but with an exact integer square root instead of the
  // original's float sqrt, which overflowed for n > ~1e308. generate_point
  // later overwrites b; the initial b only takes part in the non-singularity
  // check.
  const mpz_class b_max = sqrt(modulus - 1);
  while (true) {
    Curve c(modulus, rng.between(1, modulus - 1), rng.between(0, b_max));
    if (c.non_singular())
      return c;
  }
}

Point Curve::generate_point(Rng &rng) {
  while (true) {
    mpz_class x = rng.below(n_);
    mpz_class y = rng.below(n_);
    mpz_class b = y * y - x * x * x - a_ * x;
    mpz_mod(b.get_mpz_t(), b.get_mpz_t(), n_.get_mpz_t());

    mpz_class disc = 4 * a_ * a_ * a_ + 27 * b * b;
    mpz_mod(disc.get_mpz_t(), disc.get_mpz_t(), n_.get_mpz_t());
    if (disc != 0) {
      b_ = std::move(b);
      return Point{std::move(x), std::move(y), false};
    }
  }
}

PointResult Curve::add(const Point &p, const Point &q) const {
  Scratch s;
  Point r;
  mpz_class bad;
  if (!add_into(r, p, q, n_, a_, s, bad))
    return NotInvertible{std::move(bad)};
  return r;
}

PointResult Curve::mul(const Point &p, const mpz_class &k) const {
  Scratch s;
  mpz_class bad;
  Point total = Point::infinity();
  Point base = p;
  if (k <= 0)
    return total;

  const mp_bitcnt_t bits = mpz_sizeinbase(k.get_mpz_t(), 2);
  for (mp_bitcnt_t i = 0; i < bits; ++i) {
    if (mpz_tstbit(k.get_mpz_t(), i)) {
      if (!add_into(total, total, base, n_, a_, s, bad))
        return NotInvertible{std::move(bad)};
    }
    // As in the original, the last doubling is also performed (it may expose a
    // factor).
    if (!add_into(base, base, base, n_, a_, s, bad))
      return NotInvertible{std::move(bad)};
  }
  return total;
}

bool Curve::contains(const Point &p) const {
  if (p.inf)
    return true;
  mpz_class lhs = p.y * p.y;
  mpz_class rhs = p.x * p.x * p.x + a_ * p.x + b_;
  mpz_class diff = lhs - rhs;
  return mpz_divisible_p(diff.get_mpz_t(), n_.get_mpz_t()) != 0;
}

bool Curve::non_singular() const {
  mpz_class disc = 4 * a_ * a_ * a_ + 27 * b_ * b_;
  return mpz_divisible_p(disc.get_mpz_t(), n_.get_mpz_t()) == 0;
}

std::optional<mpz_class> Curve::singular_factor() const {
  mpz_class disc = 4 * a_ * a_ * a_ + 27 * b_ * b_;
  mpz_mod(disc.get_mpz_t(), disc.get_mpz_t(), n_.get_mpz_t());
  mpz_class g;
  mpz_gcd(g.get_mpz_t(), disc.get_mpz_t(), n_.get_mpz_t());
  if (g > 1 && g < n_)
    return g;
  return std::nullopt;
}

std::string Curve::describe() const {
  return "curve y^2 = x^3 + ax + b where\na = " + hex(a_) + "\nb = " + hex(b_) +
         "\n";
}

std::string to_string(const Point &p) {
  if (p.inf)
    return "inf";
  return "(" + hex(p.x) + ", " + hex(p.y) + ")";
}

} // namespace lenstra
