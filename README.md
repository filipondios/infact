# Lenstra

An integer factorization tool in C++20. Given a number `n`, it returns its
prime factorization using [Miller–Rabin](https://en.wikipedia.org/wiki/Miller%E2%80%93Rabin_primality_test), [trial division](https://en.wikipedia.org/wiki/Trial_division), [Pollard rho](https://en.wikipedia.org/wiki/Pollard%27s_rho_algorithm) and [elliptic-curve factorization](https://en.wikipedia.org/wiki/Lenstra_elliptic-curve_factorization) (ECM).

## Build

Requires Linux, GCC >= 13 or Clang >= 17, CMake >= 3.23 and Conan 2. Once per
machine, detect the profile; then install dependencies and build:

```bash
conan profile detect
conan install . -s compiler.cppstd=20 -s build_type=Release --build=missing
cmake --preset release
cmake --build --preset release
ctest --preset release
```

Conan writes a `CMakeUserPresets.json`. If CMake ever reports a `Duplicate
preset`, delete that file and re-run `conan install`.

The executable is `build/Release/lenstra`. GMP is built with assembly enabled
for the CPU that compiles it: do not share that Conan binary cache between
different CPU models (it can produce `illegal instruction`). On Debian/Ubuntu,
GMP needs `m4`, which the recipe declares as a tool requirement.

Other presets: replace `Release` by `Debug` in the `conan install` line and use
`debug`, `asan` (ASan+UBSan) or `tsan` (TSan) for the configure/build/test commands.

## Usage

```bash
build/Release/lenstra -n <number> [options]
```

| Option | Default | Description |
|:--|:--|:--|
| `-n`, `--number` | required | Number to factorize |
| `-b`, `--base` | `dec` | Input base: `bin`, `oct`, `dec`, `hex` (prefixes `0x`, `0b`, `0o` are accepted) |
| `-c`, `--curves` | `100` | Maximum number of ECM curves |
| `--b1` | `10000` | ECM smoothness bound: `k = lcm(1..B1)` |
| `--b2` | `100·B1` | ECM stage 2 bound (`0` disables stage 2) |
| `--max-level` | `5` | Highest auto-scaling level (1..5) when neither `--b1` nor `--curves` is given |
| `--threads` | CPU count | ECM worker threads (at least 1) |
| `--rounds` | `40` | Miller–Rabin rounds for `n >= 2^64` |
| `--seed` | random | Seed for the random generator, to reproduce a run |
| `-v`, `--verbose` | off | Print each ECM curve |
| `--json` | off | Emit structured JSON output |

### Examples

```console
# testing a composite number
$ build/Release/lenstra -n 561
561 = 3 * 11 * 17  (composite, verified with Miller-Rabin)
```

```console
# testing a prime number
$ build/Release/lenstra -n 104729
104729 is prime (Miller-Rabin).
```

```console
# using hexadecimal format to test a composite number
$ build/Release/lenstra -n 0x4DEDD4133315C883 -b hex
0x4dedd4133315c883 = 0x3 * 0x3a86e5 * 0x719f36a66d  (composite, verified with Miller-Rabin)
```

```console
# using the json option for json structured output
$ build/Release/lenstra -n 1000036000099 --json
{"number": 1000036000099, "prime": false, "factors": {"1000003": 1, "1000033": 1}}
```

Without `--b1` or `--curves`, ECM scales through five levels (B1 = 2000, 11000,
50000, 250000, 1000000) until the cofactors split, and small factors are still found
by trial division. In automatic mode `--json` has no `b1`/`curves` and
`factor_bounds` reports the B1/B2 only for primes that ECM actually found. With
`--b1` or `--curves`, `--json` reports the values given.

The base selected with `-b` also applies to the printed factors. In `--json`
output every number is decimal. Limits: `--b1 <= 10^9`, `--b2 <= 10^12`,
`--curves <= 10^9`, `--threads <= 1024`, at most 100000 decimal digits in the
input, and an explicit `--b2` must be `0` or greater than an explicit `--b1`, and
exceeding any of them is a usage error (exit 2).

### Exit codes

| Code | Meaning |
|:--|:--|
| 0 | Factorization completed, or the number is prime |
| 1 | No complete factorization within `--b1`/`--curves`; the message suggests larger values |
| 2 | Invalid input / CLI usage error |

## How it works

Miller–Rabin does not factor: it is a primality test. The tool uses it as the
first filter on every number it handles, then tries these methods in order:

1. **Primality**: `mpz_probab_prime_p` runs Baillie–PSW plus extra Miller–Rabin
   rounds (`24 + rounds`). For `n < 2^64` BPSW has no known counterexample and
   the result is treated as exact; above that, a "prime" answer is *probable*,
   not a proof. The extra bases come from GMP's internal state and do not depend
   on `--seed`. A "composite" answer is certain, because one failing base proves
   compositeness. The phrase `verified with Miller-Rabin` in the output
   therefore means "tested", not mathematically proven.
2. **Trial division**: divide by primes up to 10000, extracting all multiplicity.
3. **Perfect powers**: if a composite is `r^k`, continue with `r` and multiply
   the exponents. This is checked for every composite, at every level.
4. **Pollard rho** (Brent's variant): `f(x) = x^2 + c` with a random `c` drawn
   from `--seed`, batching the `gcd`s. It runs once per new cofactor.
5. **ECM (Lenstra)**: Montgomery curves `B*y^2 = x^3 + A*x^2 + x` built with
   Suyama's parametrization from a random `sigma`, working on `(X:Z)` only.
   - *Stage 1* multiplies the point by the prime powers up to `B1`, in blocks;
     each block ends with a `gcd`.
   - *Stage 2* (when `B2 > B1`) looks for a factor whose group order has one
     prime between `B1` and `B2`, using baby-step/giant-step with differential
     additions.
   - If a block's `gcd` equals `n`, the block is replayed one prime at a time.

Curves run on `--threads` workers; the result does not depend on the thread
count. Without `--b1` or `--curves`, ECM runs through five levels (B1 = 2000,
11000, 50000, 250000, 1000000) and moves to the next one only for the
composites the previous level could not split. A cofactor created at a higher
level still gets trial division, perfect-power detection and rho.

Whenever a factor appears, the process repeats on that factor and on
`n / factor` until every piece is prime. If the budget runs out, the result is
partial: the primes found plus the composite cofactors that remain
(exit code 1). Before returning, the tool checks that the product of the
primes (with exponents) and the cofactors equals `n`.

## License

GPL-2.0. See [LICENSE](LICENSE).
