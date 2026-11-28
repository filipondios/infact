// T1.3 ECM, baseline: port of _ecm. Affine curves; k = lcm(1..B1) built with a
// plain loop (quadratic on purpose until T3.1).
#include "lenstra/ecm.hpp"

#include <ostream>

#include "lenstra/curve.hpp"

namespace lenstra {

std::optional<mpz_class> ecm(const mpz_class& n, const Options& options, Rng& rng,
                             std::ostream& log) {
  mpz_class k = 1;
  for (unsigned long i = 2; i <= options.b1; ++i) mpz_lcm_ui(k.get_mpz_t(), k.get_mpz_t(), i);

  for (unsigned i = 0; i < options.curves; ++i) {
    Curve curve = Curve::random(n, rng);
    const Point point = curve.generate_point(rng);

    if (options.verbose) {
      log << "Curve " << i << ". b1=" << options.b1 << ". Using " << curve.describe()
          << "initial point = " << to_string(point) << '\n';
    }

    const PointResult r = curve.mul(point, k);
    if (const auto* bad = std::get_if<NotInvertible>(&r)) {
      mpz_class d;
      mpz_gcd(d.get_mpz_t(), bad->denominator.get_mpz_t(), n.get_mpz_t());
      if (d > 1 && d < n) return d;
    }
  }
  return std::nullopt;
}

}  // namespace lenstra
