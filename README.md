# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vedreal/factor128-01/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/vedreal/factor128-01/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` factors batches of up to 128 integers below 2^62 into primes,
in pure Python 3.13 standard library, as fast as possible. It reads the
single file in `/input` (`<id>.in`: first line N, then N integers) and
writes one line of space-separated prime factors per integer, in
non-decreasing order, to `/output/<id>.out`. With no `/input` file it
reads stdin and writes stdout, so the brief's sample works directly:

```text
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```

## How it is fast

1. **Batch small-factor stripping.** Every prime factor up to 10000 is
   removed from every number at once: a remainder tree computes
   (product of the primes up to 10000) mod X for each X using a few
   C-implemented big-integer divisions, and one `gcd` per number then
   reveals all of its small prime factors. That replaces about 1229
   trial divisions per number. Repeated inputs are factored once.
2. **Deterministic Miller-Rabin.** A stripped remainder up to 10000^2 is
   automatically prime. Larger remainders use bases 2, 7, 61 below
   4,759,123,141 and the seven bases 2, 325, 9375, 28178, 450775,
   9780504, 1795265022 above that, proven to decide every integer below
   2^64. Strong pseudoprimes to small base sets are caught.
3. **Prime powers first.** Exact square (`isqrt`) and cube checks run
   before Pollard rho, so squares and cubes of large primes are cheap.
4. **CRT-packed Pollard-Brent.** Hard composites are split in groups of
   up to six: one rho sequence modulo the product of the group's
   numbers is, by the Chinese remainder theorem, simultaneously the rho
   sequence modulo each of them. Batched gcds of accumulated differences
   reveal a factor of whichever number collided first; finished numbers
   drop out and the modulus shrinks. A packed step is one C big-integer
   multiply-mod instead of six Python-level steps.
5. **Pollard p-1 as a C-speed shortcut.** If a group survives a bounded
   number of rho steps, `pow(2, lcm(1..3000), M)` is evaluated in C for
   the whole group at once; `gcd(2^E - 1, M)` splits every number with
   a prime factor p where p - 1 divides E (roughly a third of hard
   semiprimes; extending the exponent further measured slower than it
   saved). Rho then resumes from its saved state.

Everything is deterministic (fixed polynomial, start value, grouping and
stage order), so two runs write identical bytes. See `BENCHMARKS.md` for
measurements and the tuning sweep behind the constants.

## License

MIT, see `LICENSE`.
