#include "lenstra/montgomery.hpp"

#include <cstddef>
#include <numeric>
#include <utility>

namespace lenstra {
namespace {

constexpr std::size_t kBlock = 128;

struct Work {
  mpz_t n, a24;
  mpz_t r0x, r0z, r1x, r1z, bx, bz;
  mpz_t cx, cz, cx1, cz1;
  mpz_t t[5], g;

  Work() {
    mpz_inits(n, a24, r0x, r0z, r1x, r1z, bx, bz, cx, cz, cx1, cz1, g, nullptr);
    for (auto &v : t)
      mpz_init(v);
  }
  ~Work() {
    mpz_clears(n, a24, r0x, r0z, r1x, r1z, bx, bz, cx, cz, cx1, cz1, g, nullptr);
    for (auto &v : t)
      mpz_clear(v);
  }
  Work(const Work &) = delete;
  Work &operator=(const Work &) = delete;
};

void save(Work &w) {
  mpz_set(w.cx, w.r0x);
  mpz_set(w.cz, w.r0z);
  mpz_set(w.cx1, w.r1x);
  mpz_set(w.cz1, w.r1z);
}

void restore(Work &w) {
  mpz_set(w.r0x, w.cx);
  mpz_set(w.r0z, w.cz);
  mpz_set(w.r1x, w.cx1);
  mpz_set(w.r1z, w.cz1);
}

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
void add_point(Work &w, mpz_t xp, mpz_t zp, mpz_t xq, mpz_t zq, mpz_t xd, mpz_t zd) {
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

LadderResult montgomery_ladder_from(const mpz_class &n, const SuyamaParams &params,
                                    const mpz_class &bx, const mpz_class &bz, const mpz_class &k) {
  static thread_local Work w; // reused across calls: no heap in the hot ladder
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

  const std::size_t total = static_cast<std::size_t>(mpz_sizeinbase(k.get_mpz_t(), 2)) - 1;
  auto step = [&](std::size_t s) {
    const mp_bitcnt_t bit = static_cast<mp_bitcnt_t>(total - 1 - s);
    if (mpz_tstbit(k.get_mpz_t(), bit)) {
      add_point(w, w.r0x, w.r0z, w.r1x, w.r1z, w.bx, w.bz);
      double_point(w, w.r1x, w.r1z);
    } else {
      add_point(w, w.r1x, w.r1z, w.r0x, w.r0z, w.bx, w.bz);
      double_point(w, w.r0x, w.r0z);
    }
  };
  auto check = [&]() -> bool {
    mpz_gcd(w.g, w.r0z, w.n);
    if (mpz_cmp_ui(w.g, 1) > 0 && mpz_cmp(w.g, w.n) < 0) {
      mpz_class factor;
      mpz_set(factor.get_mpz_t(), w.g);
      out.factor = std::move(factor);
      return true;
    }
    return false;
  };

  save(w);
  for (std::size_t s = 0; s < total; ++s) {
    if (s % kBlock == 0)
      save(w);
    step(s);
    if ((s + 1) % kBlock != 0 && s + 1 != total)
      continue;
    if (check())
      return out;
    if (mpz_cmp(w.g, w.n) == 0) {
      // All factors fell in one block: replay it one step at a time.
      restore(w);
      for (std::size_t j = (s / kBlock) * kBlock; j <= s; ++j) {
        step(j);
        if (check())
          return out;
      }
    }
  }

  mpz_set(out.x.get_mpz_t(), w.r0x);
  mpz_set(out.z.get_mpz_t(), w.r0z);
  if (check()) {
    out.x = 0;
    out.z = 0;
  }
  return out;
}

LadderResult montgomery_ladder(const mpz_class &n, const SuyamaParams &params, const mpz_class &k) {
  return montgomery_ladder_from(n, params, params.x, params.z, k);
}

namespace {

constexpr unsigned kD = 210;

struct Stage2Work {
  mpz_t baby_x[48], baby_z[48];
  mpz_t dq_x, dq_z, prev_x, prev_z, cur_x, cur_z, old_x, old_z;
  mpz_t prod, g, diff, tmp;

  Stage2Work() {
    for (int i = 0; i < 48; ++i) {
      mpz_init(baby_x[i]);
      mpz_init(baby_z[i]);
    }
    mpz_inits(dq_x, dq_z, prev_x, prev_z, cur_x, cur_z, old_x, old_z, prod, g, diff, tmp, nullptr);
  }
  ~Stage2Work() {
    for (int i = 0; i < 48; ++i) {
      mpz_clear(baby_x[i]);
      mpz_clear(baby_z[i]);
    }
    mpz_clears(dq_x, dq_z, prev_x, prev_z, cur_x, cur_z, old_x, old_z, prod, g, diff, tmp, nullptr);
  }
  Stage2Work(const Stage2Work &) = delete;
  Stage2Work &operator=(const Stage2Work &) = delete;
};

} // namespace

std::optional<mpz_class> ecm_stage2(const mpz_class &n, const SuyamaParams &params,
                                    const LadderResult &q, unsigned long b1, unsigned long b2) {
  if (b2 <= b1 || q.z == 0)
    return std::nullopt;

  Stage2Work s;
  Work w;
  mpz_set(w.n, n.get_mpz_t());
  mpz_set(w.a24, params.a24.get_mpz_t());

  int count = 0;
  for (unsigned j = 1; j < kD && count < 48; ++j) {
    if (std::gcd(j, kD) != 1)
      continue;
    const auto baby = montgomery_ladder_from(n, params, q.x, q.z, mpz_class(j));
    if (baby.factor)
      return baby.factor;
    mpz_set(s.baby_x[count], baby.x.get_mpz_t());
    mpz_set(s.baby_z[count], baby.z.get_mpz_t());
    ++count;
  }
  const auto dq = montgomery_ladder_from(n, params, q.x, q.z, mpz_class(kD));
  const auto twice = montgomery_ladder_from(n, params, q.x, q.z, mpz_class(2 * kD));
  if (dq.factor)
    return dq.factor;
  if (twice.factor)
    return twice.factor;
  mpz_set(s.dq_x, dq.x.get_mpz_t());
  mpz_set(s.dq_z, dq.z.get_mpz_t());
  mpz_set(s.prev_x, dq.x.get_mpz_t());
  mpz_set(s.prev_z, dq.z.get_mpz_t());
  mpz_set(s.cur_x, twice.x.get_mpz_t());
  mpz_set(s.cur_z, twice.z.get_mpz_t());

  for (unsigned long value = 2 * kD; value <= b2 + kD; value += kD) {
    if (value > kD) {
      mpz_set(s.old_x, s.cur_x);
      mpz_set(s.old_z, s.cur_z);
      add_point(w, s.cur_x, s.cur_z, s.prev_x, s.prev_z, s.dq_x, s.dq_z);
      mpz_set(s.prev_x, s.old_x);
      mpz_set(s.prev_z, s.old_z);
    }
    if (value <= b1)
      continue;
    mpz_set_ui(s.prod, 1);
    for (int i = 0; i < count; ++i) {
      mpz_mul(s.tmp, s.cur_x, s.baby_z[i]);
      mpz_mul(s.diff, s.baby_x[i], s.cur_z);
      mpz_sub(s.diff, s.tmp, s.diff);
      mpz_mod(s.diff, s.diff, n.get_mpz_t());
      mpz_mul(s.prod, s.prod, s.diff);
      mpz_mod(s.prod, s.prod, n.get_mpz_t());
    }
    mpz_gcd(s.g, s.prod, n.get_mpz_t());
    if (mpz_cmp_ui(s.g, 1) > 0 && mpz_cmp(s.g, n.get_mpz_t()) < 0) {
      mpz_class factor;
      mpz_set(factor.get_mpz_t(), s.g);
      return factor;
    }
  }
  return std::nullopt;
}

} // namespace lenstra
