# Benchmarks and tuning

Local machine: shared 1.5-CPU VM, Python 3.12.3 (the grader runs
Python 3.13 on one dedicated CPU, where a do-nothing entry takes
0.04-0.07 s wall and the reference 0.12-0.22 s per hidden test).
Absolute local times are inflated and noisy, so the useful numbers are
ratios measured back-to-back on identical inputs, min of 3 runs,
process CPU time, `solve()` in-process unless stated otherwise.

## Against a reference-like implementation

Reference-like = trial division by primes below 1000, Miller-Rabin with
the seven deterministic 64-bit bases, individual Pollard-Brent with a
gcd every 128 steps (the design the rules describe). Generated sets of
128 numbers mimicking the hidden-test kinds, two seeds each, outputs
verified (product equals input, factors prime and sorted):

| set kind | reference | this entry | ratio |
|---|---:|---:|---:|
| 5 semiprimes ~2^31 factors + 6 ~2^27 + mixed | 849 ms | 742 ms | 0.87 |
| mid-sized products (smaller factor 2^19-2^28) | 119 ms | 105 ms | 0.88 |
| small prime (10^3-10^9) x large prime | 1426 ms | 1276 ms | 0.90 |
| mostly primes | 84 ms | 68 ms | 0.80 |
| prime powers + smooth | 174 ms | 38 ms | 0.22 |
| uniform random below 2^62 | 78 ms | 83 ms | 1.06 |
| near 2^62 + large semiprimes | 715 ms | 529 ms | 0.74 |
| **total** | **6892 ms** | **5681 ms** | **0.82** |

(The small-prime and near-top sets above are deliberately harder than
the hidden tests are sized to be; they stress the rho core.)

## Public examples, end to end

`python3 -P -s main.py` as a subprocess, stdin/stdout, 7 runs, exact
byte match with the kit reference outputs and identical bytes on
repeated runs:

| example | wall min | wall median | child CPU min |
|---|---:|---:|---:|
| ex1-brief (3 numbers) | 91 ms | 107 ms | 55 ms |
| ex2-edges (15 numbers) | 121 ms | 156 ms | 85 ms |
| p1-practice (89 numbers) | 126 ms | 135 ms | 93 ms |
| p2-full (128 numbers) | 106 ms | 114 ms | 72 ms |

In-process `solve()` alone: p1-practice about 57-59 ms CPU, p2-full
about 37-38 ms CPU locally. The `/input/<id>.in` -> `/output/<id>.out`
path was also exercised directly and produced the sample output.

## Tuning sweep

Twelve inputs (p1, p2, and generated hard / mid / small-large / uniform
/ mostly-prime sets at two seeds), total CPU across all twelve,
min of 3 per input. One constant changed at a time from the shipped
configuration (GROUP=6, BATCH=128, RHO_BOUND=2048, P1_BOUND=3000,
no p-1 extension, STRIP=10000):

| variant | total CPU |
|---|---:|
| shipped configuration | 1586-1597 ms |
| no Pollard p-1 stage | 2016 ms |
| rho bound 512 / 1024 / 4096 (vs 2048) | 1989 / 1655 / 1642 ms |
| p-1 exponent lcm(1..2000) / lcm(1..4000) / lcm(1..5000) | 1613 / 1700 / 2028 ms |
| extend p-1 exponent to lcm(1..10000) for large survivors | 1689-1886 ms |
| group size 1 / 2 / 4 / 8 (vs 6) | 2337 / 2110 / 1597 / 1671 ms |
| gcd batch 64 / 256 (vs 128) | 1597 / 1959 ms |
| strip bound 3000 / 5000 / 20000 / 40000 (vs 10000) | 1608 / 1599 / 1612 / 1664 ms incl. startup |

Notes behind the constants:

- Pollard p-1 with exponent lcm(1..3000) splits about 33% of random
  semiprimes with both factors near 2^31 (98/300 simulated), 38% near
  2^28, 47% near 2^24, at one C `pow` per group. Extra bases never
  helped in simulation (0/160+ conditional successes): if 2^E is not
  1 mod p, the subgroup index is almost always large. Extending the
  exponent to lcm(1..10000) costs a second, much larger `pow` and
  measured slower overall, so it was removed.
- CRT packing is the other big win: a packed rho step modulo a
  ~370-bit product costs roughly 4x a 62-bit step in C big-integer
  arithmetic but advances six numbers at once, and finished numbers
  drop out so the modulus shrinks.
- Remainder-tree stripping: gcd against the primorial for 128 numbers
  took 1.49 ms direct vs 0.47 ms via the remainder tree locally.
  Sieve plus primorial startup is about 0.6 ms.

## Correctness checks

- All four public examples match the kit reference outputs byte for
  byte, twice each (deterministic).
- Naive trial-division fuzz: every integer 2..1999.
- Constructed fuzz: 120 numbers (semiprimes, prime powers, products of
  2-4 primes, large primes, uniform draws, p^2 q), verified by product,
  sortedness and independent Miller-Rabin primality of every factor.
- Specials: 2047, 3215031751 and 3825123056546413051 (strong
  pseudoprimes to small base sets, the last to the first eleven prime
  bases), Carmichael numbers 561/1105/1729/41041, 341550071728321,
  2^62-1, the largest prime below 2^62, 2^61, 3^39, squares and cubes
  of large primes, a product of two primes near 2^31, duplicates.
- The p-1 exponent was verified to equal lcm(1..3000) exactly
  (divisible by every integer up to 3000, equal to the prime-power
  product).
