#include "lenstra/montgomery.hpp"
#include <algorithm>
#include <cstddef>
#include <functional>
#include <numeric>
#include <utility>

namespace lenstra {
namespace {

struct Work {
  mpz_t n, a24;
  mpz_t r0x, r0z, r1x, r1z, bx, bz;
  mpz_t t[5], g;

  Work() {
    mpz_inits(n, a24, r0x, r0z, r1x, r1z, bx, bz, g, nullptr);
    for (auto &v : t)
      mpz_init(v);
  }

  ~Work() {
    mpz_clears(n, a24, r0x, r0z, r1x, r1z, bx, bz, g, nullptr);
    for (auto &v : t)
      mpz_clear(v);
  }

  Work(const Work &) = delete;
  Work &operator=(const Work &) = delete;
};

void double_point(Work &w, mpz_t x, mpz_t z) {
  mpz_add(w.t[0], x, z);
  mpz_mul(w.t[0], w.t[0], w.t[0]);
  mpz_mod(w.t[0], w.t[0], w.n); // s
  mpz_sub(w.t[1], x, z);
  mpz_mul(w.t[1], w.t[1], w.t[1]);
  mpz_mod(w.t[1], w.t[1], w.n);    // d
  mpz_sub(w.t[2], w.t[0], w.t[1]); // t
  mpz_mul(w.t[3], w.t[0], w.t[1]);
  mpz_mod(w.t[3], w.t[3], w.n); // X'
  mpz_mul(w.t[4], w.a24, w.t[2]);
  mpz_add(w.t[4], w.t[4], w.t[1]);
  mpz_mod(w.t[4], w.t[4], w.n); // d + A24*t
  mpz_mul(w.t[2], w.t[2], w.t[4]);
  mpz_mod(w.t[2], w.t[2], w.n); // Z'
  mpz_set(x, w.t[3]);
  mpz_set(z, w.t[2]);
}

/// Differential addition: P = (Xp:Zp), Q = (Xq:Zq), P-Q = (Xd:Zd).
void add_point(Work &w, mpz_t xp, mpz_t zp, mpz_t xq, mpz_t zq, mpz_t xd,
               mpz_t zd) {
  mpz_sub(w.t[0], xp, zp);
  mpz_add(w.t[1], xq, zq);
  mpz_mul(w.t[0], w.t[0], w.t[1]);
  mpz_mod(w.t[0], w.t[0], w.n); // a
  mpz_add(w.t[1], xp, zp);
  mpz_sub(w.t[2], xq, zq);
  mpz_mul(w.t[1], w.t[1], w.t[2]);
  mpz_mod(w.t[1], w.t[1], w.n); // b
  mpz_add(w.t[2], w.t[0], w.t[1]);
  mpz_mul(w.t[2], w.t[2], w.t[2]);
  mpz_mul(w.t[2], w.t[2], zd);
  mpz_mod(w.t[2], w.t[2], w.n); // X
  mpz_sub(w.t[3], w.t[0], w.t[1]);
  mpz_mul(w.t[3], w.t[3], w.t[3]);
  mpz_mul(w.t[3], w.t[3], xd);
  mpz_mod(w.t[3], w.t[3], w.n); // Z
  mpz_set(xp, w.t[2]);
  mpz_set(zp, w.t[3]);
}

} // namespace

ParamResult suyama(const mpz_class &n, const mpz_class &sigma) {
  const mpz_class u = sigma * sigma - 5;
  const mpz_class v = 4 * sigma;
  const mpz_class u3 = u * u * u;
  const mpz_class v3 = v * v * v;

  mpz_class den = 16 * u3 * v;
  mpz_mod(den.get_mpz_t(), den.get_mpz_t(), n.get_mpz_t());
  mpz_class g;
  mpz_gcd(g.get_mpz_t(), den.get_mpz_t(), n.get_mpz_t());

  if (g > 1 && g < n)
    return {std::nullopt, g};

  if (g == n)
    return {};

  mpz_class inv;
  if (mpz_invert(inv.get_mpz_t(), den.get_mpz_t(), n.get_mpz_t()) == 0)
    return {};

  mpz_class num = (v - u) * (v - u) * (v - u) * (3 * u + v);
  mpz_mod(num.get_mpz_t(), num.get_mpz_t(), n.get_mpz_t());
  mpz_class a24 = num * inv;
  mpz_mod(a24.get_mpz_t(), a24.get_mpz_t(), n.get_mpz_t());

  mpz_class x = u3, z = v3;
  mpz_mod(x.get_mpz_t(), x.get_mpz_t(), n.get_mpz_t());
  mpz_mod(z.get_mpz_t(), z.get_mpz_t(), n.get_mpz_t());
  mpz_gcd(g.get_mpz_t(), z.get_mpz_t(), n.get_mpz_t());

  if (g > 1 && g < n)
    return {std::nullopt, g};

  if (g == n)
    return {};

  mpz_class invz;
  if (mpz_invert(invz.get_mpz_t(), z.get_mpz_t(), n.get_mpz_t()) == 0)
    return {};

  x = x * invz % n;
  ParamResult result;
  result.params = SuyamaParams{x, mpz_class(1), a24};
  return result;
}

LadderResult montgomery_ladder_from(const mpz_class &n,
                                    const SuyamaParams &params,
                                    const mpz_class &bx, const mpz_class &bz,
                                    const mpz_class &k) {
  static thread_local Work w;
  mpz_set(w.n, n.get_mpz_t());
  mpz_set(w.a24, params.a24.get_mpz_t());
  mpz_set(w.bx, bx.get_mpz_t());
  mpz_set(w.bz, bz.get_mpz_t());

  LadderResult out;
  if (k <= 0) {
    out.x = 0;
    out.z = 0;
    return out;
  }

  mpz_set(w.r0x, w.bx);
  mpz_set(w.r0z, w.bz);
  mpz_set(w.r1x, w.bx);
  mpz_set(w.r1z, w.bz);
  double_point(w, w.r1x, w.r1z);

  const std::size_t total =
      static_cast<std::size_t>(mpz_sizeinbase(k.get_mpz_t(), 2)) - 1;

  for (std::size_t s = 0; s < total; ++s) {
    const mp_bitcnt_t bit = static_cast<mp_bitcnt_t>(total - 1 - s);

    if (mpz_tstbit(k.get_mpz_t(), bit)) {
      add_point(w, w.r0x, w.r0z, w.r1x, w.r1z, w.bx, w.bz);
      double_point(w, w.r1x, w.r1z);

    } else {
      add_point(w, w.r1x, w.r1z, w.r0x, w.r0z, w.bx, w.bz);
      double_point(w, w.r0x, w.r0z);
    }
  }

  // One gcd at the end. A prefix of the bits of k is not a smooth multiple of
  // anything, so intermediate checkpoints say nothing; callers that need to
  // recover from gcd == n split k into blocks of prime powers (see ecm_stage1).
  mpz_set(out.x.get_mpz_t(), w.r0x);
  mpz_set(out.z.get_mpz_t(), w.r0z);
  mpz_gcd(w.g, w.r0z, w.n);

  if (mpz_cmp_ui(w.g, 1) > 0 && mpz_cmp(w.g, w.n) < 0) {
    mpz_class factor;
    mpz_set(factor.get_mpz_t(), w.g);
    out.factor = std::move(factor);
    out.x = 0;
    out.z = 0;
  }
  return out;
}

LadderResult montgomery_ladder(const mpz_class &n, const SuyamaParams &params,
                               const mpz_class &k) {
  return montgomery_ladder_from(n, params, params.x, params.z, k);
}

namespace {

constexpr unsigned kD = 210;
constexpr int kBabySteps = 24;     // j in [1, kD/2) coprime to kD: phi(210) / 2
constexpr unsigned kGcdEvery = 64; // giant steps per gcd;

struct Stage2Work {
  mpz_t baby_x[kBabySteps], baby_z[kBabySteps];
  mpz_t dq_x, dq_z, prev_x, prev_z, cur_x, cur_z, old_x, old_z;
  mpz_t ck_prev_x, ck_prev_z, ck_cur_x,
      ck_cur_z; // state at the start of a batch
  mpz_t prod, step_prod, g, diff, tmp;

  Stage2Work() {
    for (int i = 0; i < kBabySteps; ++i) {
      mpz_init(baby_x[i]);
      mpz_init(baby_z[i]);
    }

    mpz_inits(dq_x, dq_z, prev_x, prev_z, cur_x, cur_z, old_x, old_z, ck_prev_x,
              ck_prev_z, ck_cur_x, ck_cur_z, prod, step_prod, g, diff, tmp,
              nullptr);
  }

  ~Stage2Work() {
    for (int i = 0; i < kBabySteps; ++i) {
      mpz_clear(baby_x[i]);
      mpz_clear(baby_z[i]);
    }

    mpz_clears(dq_x, dq_z, prev_x, prev_z, cur_x, cur_z, old_x, old_z,
               ck_prev_x, ck_prev_z, ck_cur_x, ck_cur_z, prod, step_prod, g,
               diff, tmp, nullptr);
  }
  Stage2Work(const Stage2Work &) = delete;
  Stage2Work &operator=(const Stage2Work &) = delete;
};

} // namespace

// Covers every integer c = m*D +- j (gcd(j, D) = 1, 0 < j < D/2) with b1 < c <=
// b2: the curve point Q has order dividing c exactly when (m*D)Q = +-(j)Q, i.e.
// when X_mD * Z_j - X_j * Z_mD vanishes modulo a prime of n. Using only j < D/2
// and both signs visits each integer once.
std::optional<mpz_class> ecm_stage2(const mpz_class &n,
                                    const SuyamaParams &params,
                                    const LadderResult &q, unsigned long b1,
                                    unsigned long b2,
                                    const std::function<bool()> &cancelled) {
  if (b2 <= b1 || q.z == 0)
    return std::nullopt;

  Stage2Work s;
  Work w;
  mpz_set(w.n, n.get_mpz_t());
  mpz_set(w.a24, params.a24.get_mpz_t());

  int count = 0;
  for (unsigned j = 1; j < kD / 2; ++j) {
    if (std::gcd(j, kD) != 1)
      continue;

    const auto baby = montgomery_ladder_from(n, params, q.x, q.z, mpz_class(j));
    if (baby.factor)
      return baby.factor;

    mpz_set(s.baby_x[count], baby.x.get_mpz_t());
    mpz_set(s.baby_z[count], baby.z.get_mpz_t());
    ++count;
  }

  // Start at the giant step whose window contains b1 + 1, so the stretch just
  // above B1 is covered. From m = 2 on, (m-1)D and mD are available for
  // differential addition; for m = 1 the first step is a doubling instead.
  unsigned long m = std::max(1UL, b1 / kD);
  const auto dq = montgomery_ladder_from(n, params, q.x, q.z, mpz_class(kD));

  if (dq.factor)
    return dq.factor;

  mpz_set(s.dq_x, dq.x.get_mpz_t());
  mpz_set(s.dq_z, dq.z.get_mpz_t());
  bool have_prev = m > 1;

  if (have_prev) {
    const auto prev =
        montgomery_ladder_from(n, params, q.x, q.z, mpz_class((m - 1) * kD));

    if (prev.factor)
      return prev.factor;

    mpz_set(s.prev_x, prev.x.get_mpz_t());
    mpz_set(s.prev_z, prev.z.get_mpz_t());
  }
  const auto cur =
      montgomery_ladder_from(n, params, q.x, q.z, mpz_class(m * kD));

  if (cur.factor)
    return cur.factor;

  mpz_set(s.cur_x, cur.x.get_mpz_t());
  mpz_set(s.cur_z, cur.z.get_mpz_t());

  // (cur, prev) <- (cur + D, cur) by differential addition (cur - D = prev).
  auto advance = [&]() {
    mpz_set(s.old_x, s.cur_x);
    mpz_set(s.old_z, s.cur_z);

    if (have_prev)
      add_point(w, s.cur_x, s.cur_z, s.dq_x, s.dq_z, s.prev_x, s.prev_z);
    else
      double_point(w, s.cur_x, s.cur_z);
    mpz_set(s.prev_x, s.old_x);
    mpz_set(s.prev_z, s.old_z);
    have_prev = true;
  };

  // diff_i = X_cur * Z_baby_i - X_baby_i * Z_cur, reduced mod n.
  auto term = [&](int i) {
    mpz_mul(s.tmp, s.cur_x, s.baby_z[i]);
    mpz_mul(s.diff, s.baby_x[i], s.cur_z);
    mpz_sub(s.diff, s.tmp, s.diff);
    mpz_mod(s.diff, s.diff, n.get_mpz_t());
  };

  auto proper = [&]() {
    return mpz_cmp_ui(s.g, 1) > 0 && mpz_cmp(s.g, n.get_mpz_t()) < 0;
  };

  auto take_g = [&]() {
    mpz_class factor;
    mpz_set(factor.get_mpz_t(), s.g);
    return factor;
  };

  // The window of giant step m starts at m*D - D/2: stop once it is above b2,
  // that is for m > floor((b2 + D/2) / D), written so that it cannot overflow.
  const unsigned long last_m = b2 / kD + (b2 % kD >= kD / 2 ? 1 : 0);
  auto in_range = [&](unsigned long step) { return step <= last_m; };

  while (in_range(m)) {
    if (cancelled && cancelled())
      return std::nullopt;

    mpz_set(s.ck_cur_x, s.cur_x);
    mpz_set(s.ck_cur_z, s.cur_z);
    mpz_set(s.ck_prev_x, s.prev_x);
    mpz_set(s.ck_prev_z, s.prev_z);
    const bool ck_have_prev = have_prev;
    const unsigned long batch_start = m;

    // One gcd per batch of giant steps: the product of all their terms.
    mpz_set_ui(s.prod, 1);
    for (unsigned k = 0; k < kGcdEvery && in_range(m); ++k, ++m) {
      for (int i = 0; i < count; ++i) {
        term(i);
        mpz_mul(s.prod, s.prod, s.diff);
        mpz_mod(s.prod, s.prod, n.get_mpz_t());
      }
      advance();
    }

    mpz_gcd(s.g, s.prod, n.get_mpz_t());

    if (proper())
      return take_g();
    if (mpz_cmp(s.g, n.get_mpz_t()) != 0)
      continue;

    // Every prime of n divided the batch product: replay it from the
    // checkpoint, one giant step at a time and, if a step alone gives n, one
    // term at a time. Replaying walks the same steps, so the state ends where
    // the batch ended.
    mpz_set(s.cur_x, s.ck_cur_x);
    mpz_set(s.cur_z, s.ck_cur_z);
    mpz_set(s.prev_x, s.ck_prev_x);
    mpz_set(s.prev_z, s.ck_prev_z);
    have_prev = ck_have_prev;

    for (unsigned long step = batch_start; step < m; ++step) {
      mpz_set_ui(s.step_prod, 1);

      for (int i = 0; i < count; ++i) {
        term(i);
        mpz_mul(s.step_prod, s.step_prod, s.diff);
        mpz_mod(s.step_prod, s.step_prod, n.get_mpz_t());
      }

      mpz_gcd(s.g, s.step_prod, n.get_mpz_t());
      if (proper())
        return take_g();

      if (mpz_cmp(s.g, n.get_mpz_t()) == 0) {
        for (int i = 0; i < count; ++i) {
          term(i);
          mpz_gcd(s.g, s.diff, n.get_mpz_t());

          if (proper())
            return take_g();
        }
      }
      advance();
    }
  }
  return std::nullopt;
}

} // namespace lenstra
