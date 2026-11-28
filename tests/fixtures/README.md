# Reference fixtures (T0.3)

Static data captured once from the original Python implementation (last present
in commit `df34e52`, generator `tools/gen_fixtures.py`; both are gone from the
tree). **Do not edit by hand.** Phase 2 changes some outputs on purpose: update
the affected fixtures and list them in `CHANGELOG.md`.

| File | Content |
|:--|:--|
| `factorization.tsv` | (a) `category`, `n`, `p^e,p^e,...`, `python`. 2660 cases: every n in 2..1999, random n <= 10^9, balanced semiprimes (20-40 bit factors), Carmichael numbers, prime powers, smooth numbers. Truth is by construction or trial division; the `python` column is what the Python code did with default options and a fixed seed (`ok`, `incomplete`, or `skipped` when not run, e.g. 32-40 bit semiprimes). |
| `primality.tsv` | (b) `category`, `n`, `is_prime`. 527 vectors, including strong pseudoprimes, Carmichael, Mersenne, Fermat and 2^64 boundaries. Truth from a deterministic Miller-Rabin (first 13 prime bases, exact below 3.3e24) or by construction. |
| `curve_ops.tsv` | (c) point addition and scalar multiplication over prime moduli, generated with `python/lib/curve.py`. Points are `x,y` or `O` (infinity). |
| `cli_cases.json` | (d) CLI behaviour: `args`, `exit_code`, `stdout`, `stderr`. `seconds` is `null` and `Time: <t> s.` is normalised. `stdout_mode`: `exact`, `json` (compare parsed values), `contains`, `ignore`. Argparse usage/error wording is Python-version dependent: use `stderr_contains`, not `stderr`. `known_divergence` marks cases where the C++ port intentionally differs. |
