// T1.6 Orquestador: port de factorize/_factorize con pila de trabajo en lugar de recursión.
#include "lenstra/factor.hpp"

#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "lenstra/ecm.hpp"
#include "lenstra/primality.hpp"
#include "lenstra/rho.hpp"
#include "lenstra/trial_division.hpp"

namespace lenstra {

Result factorize(const mpz_class& n, const Options& options, Rng& rng, std::ostream& log) {
  if (n < 1) throw std::invalid_argument("factorize: n must be >= 1");

  Result result;
  if (n == 1) return result;

  std::vector<mpz_class> pending{n};
  while (!pending.empty()) {
    const mpz_class current = std::move(pending.back());
    pending.pop_back();
    if (current == 1) continue;

    if (is_prime(current, options.rounds)) {
      ++result.primes[current];
      continue;
    }

    std::optional<mpz_class> d = trial_division(current);
    if (!d) d = pollard_rho(current);
    if (!d) d = ecm(current, options, rng, log);
    if (!d || *d <= 1 || *d >= current || current % *d != 0) {
      // T1.6 no entrega resultados parciales (T2.3): el cofactor fallado marca
      // la salida como incompleta y `main` imprime el mensaje del original.
      Result failed;
      failed.unfactored.push_back(current);
      return failed;
    }

    pending.push_back(*d);
    pending.push_back(current / *d);
  }

  mpz_class product = 1;
  for (const auto& [p, e] : result.primes) {
    mpz_class pe;
    mpz_pow_ui(pe.get_mpz_t(), p.get_mpz_t(), e);
    product *= pe;
  }
  if (product != n) throw std::logic_error("factorize: product of factors != n");
  return result;
}

}  // namespace lenstra
