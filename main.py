"""Factor up to 128 integers below 2^62 into primes, as fast as pure Python allows.

Pipeline:
  1. Strip every prime factor <= 10000 from every number at once.  A
     remainder tree computes (product of those primes) mod X for each X
     with a handful of C-implemented big-integer divisions, and one gcd
     per number then reveals all its small prime factors.  This replaces
     ~1229 trial divisions per number.  Distinct small primes are
     recovered by factoring the (usually tiny) gcd itself and divided
     out with multiplicity.  Repeated inputs are factored once.
  2. A stripped remainder <= 10000^2 is prime (a composite would need a
     factor <= its square root <= 10000, which step 1 removed).  Larger
     remainders get a deterministic Miller-Rabin test: bases 2, 7, 61
     below 4,759,123,141, and the seven bases 2, 325, 9375, 28178,
     450775, 9780504, 1795265022 above that, proven to decide every
     integer below 2^64 (inputs are below 2^62).  Strong pseudoprimes
     to small base sets are caught.
  3. Composite remainders get exact square (isqrt) and cube checks, so
     prime powers never reach Pollard rho.
  4. The rest are split in groups of up to six by Pollard's rho with
     Brent's cycle search, packed through the Chinese remainder theorem:
     one sequence y <- y^2 + 1 modulo M = product of the group's numbers
     is simultaneously the rho sequence modulo each of them, and a
     batched gcd of accumulated differences against M reveals a factor
     of whichever number collided first.  Finished numbers drop out and
     M shrinks.  Big-integer multiplication in C makes a packed step
     much cheaper than six separate Python steps.
  5. If a group survives a bounded number of rho steps, Pollard's p-1
     method is tried on the whole group at once: pow(2, E, M) with
     E = lcm(1..3000) is a single C-implemented exponentiation, and
     gcd(2^E - 1, M) splits every number having a prime factor p with
     p - 1 dividing E (about a third of hard semiprimes; extending the
     exponent further measured slower than it saved).  Rho then resumes
     from its saved state for whatever is left.

Everything is deterministic (fixed polynomial, start value, grouping and
stage order), so two runs write identical bytes.  Input is the single
file in /input (<id>.in), answer to /output/<id>.out; with no /input
file, stdin/stdout are used (the brief's sample).  Standard library only.
"""

from itertools import compress
from math import gcd, isqrt, prod
from os import listdir

STRIP = 10000
STRIP_SQUARED = STRIP * STRIP
GROUP = 6          # numbers packed into one CRT rho sequence
BATCH = 128        # rho steps per batched gcd
RHO_BOUND = 2048   # packed rho steps before trying Pollard p-1
P1_BOUND = 3000    # first p-1 stage: exponent lcm(1..P1_BOUND)


# ---------------------------------------------------------------- sieve --
def _primes_upto(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            start = i * i
            bs[start::i] = b"\x00" * ((limit - start) // i + 1)
    return list(compress(range(limit + 1), bs))


PRIMES = _primes_upto(STRIP)


def _product(values):
    """Product of many small ints: C prod() over chunks, then a tree."""
    parts = [prod(values[i:i + 32]) for i in range(0, len(values), 32)]
    while len(parts) > 1:
        nxt = [parts[i] * parts[i + 1] for i in range(0, len(parts) - 1, 2)]
        if len(parts) & 1:
            nxt.append(parts[-1])
        parts = nxt
    return parts[0] if parts else 1


PRIMORIAL = _product(PRIMES)

# ------------------------------------------------------- p-1 exponents --
# lcm(1..B) = product over primes p <= B of the largest power of p <= B.
# Built lazily: prime-only inputs never pay for it.
_P1_EXPONENT = None


def _prime_power_product(bound, base_bound=1):
    """Product of p^(e(bound)-e(base_bound)) over primes p <= bound,
    where e(B) is the exponent of p in lcm(1..B)."""
    values = []
    for p in PRIMES:
        if p > bound:
            break
        exponent = 0
        power = 1
        while power * p <= bound:
            power *= p
            exponent += 1
        base_exponent = 0
        power = 1
        while power * p <= base_bound:
            power *= p
            base_exponent += 1
        if exponent > base_exponent:
            values.append(p ** (exponent - base_exponent))
    return _product(values)


def _p1_exponent():
    global _P1_EXPONENT
    if _P1_EXPONENT is None:
        _P1_EXPONENT = _prime_power_product(P1_BOUND)
    return _P1_EXPONENT


# ---------------------------------------------------------- primality --
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_BASES_SMALL = (2, 7, 61)  # deterministic below 4,759,123,141
_SMALL_LIMIT = 4759123141


def is_prime(n):
    """Deterministic Miller-Rabin for odd n with no factor <= STRIP."""
    bases = _BASES_SMALL if n < _SMALL_LIMIT else _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


# ------------------------------------------------------------- classify --
def _classify(n, out, jobs):
    """n > 1 has no prime factor <= STRIP.  Append its prime factors to
    out, queueing hard composite parts as [value, out] jobs."""
    if n <= STRIP_SQUARED or is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _classify(r, out, jobs)
        _classify(r, out, jobs)
        return
    # Cube root via float is only a hint; cubes are checked exactly and
    # a small window covers float rounding at 62 bits.
    t = round(n ** (1.0 / 3.0))
    for cand in (t - 2, t - 1, t, t + 1, t + 2):
        if cand > 1 and cand * cand * cand == n:
            _classify(cand, out, jobs)
            _classify(cand, out, jobs)
            _classify(cand, out, jobs)
            return
    jobs.append([n, out])


def _split_job(job, d, jobs):
    n, out = job
    _classify(d, out, jobs)
    _classify(n // d, out, jobs)


# ------------------------------------------------- individual rho retry --
def _rho_individual(n, c):
    """Plain Brent rho for one n; used only when a packed batch catches
    both factors of a number in a single step (very rare)."""
    while True:
        y = 2
        g = 1
        r = 1
        x = ys = 0
        while g == 1:
            x = y
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                m = BATCH if r - k > BATCH else r - k
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _isolate(n, x, ys, c, steps):
    """Replay one packed sub-batch modulo n alone, looking for a proper
    factor among the per-step gcds.  None if a single step hits both."""
    y = ys
    for _ in range(steps):
        y = (y * y + c) % n
        g = gcd(x - y, n)
        if g == n:
            return None
        if g > 1:
            return g
    return None


# ------------------------------------------------------ packed rho+p-1 --
def _process_group(group, jobs):
    """Split every job in group (1..GROUP hard composites).  Split parts
    are classified into out lists / the shared jobs queue."""
    active = group
    modulus = 1
    for n, _out in active:
        modulus *= n
    c = 1
    y = 2
    x = 2
    r = 1
    evals = 0
    p1_done = False

    def finish_with(g, replay=None):
        """Remove every active job that g splits; return the survivors.
        replay=(x, ys, steps) enables per-step isolation when g catches
        both factors of a job."""
        survivors = []
        for job in active:
            n = job[0]
            gg = gcd(g, n)
            if gg == 1:
                survivors.append(job)
            elif gg < n:
                _split_job(job, gg, jobs)
            else:
                d = None
                if replay is not None:
                    d = _isolate(n, replay[0] % n, replay[1] % n, c, replay[2])
                if d is None:
                    d = _rho_individual(n, c + 1)
                _split_job(job, d, jobs)
        return survivors

    def shrink(survivors):
        nonlocal modulus, x, y
        modulus = 1
        for n, _out in survivors:
            modulus *= n
        if modulus > 1:
            x %= modulus
            y %= modulus

    while active:
        x = y
        k = 0
        while k < r and active:
            if not p1_done and evals >= RHO_BOUND:
                # Pollard p-1 on the whole surviving group at once.
                p1_done = True
                a = pow(2, _p1_exponent(), modulus)
                g = gcd(a - 1, modulus)
                if g > 1:
                    active = finish_with(g)
                    if not active:
                        break
                    shrink(active)
                continue
            m = BATCH if r - k > BATCH else r - k
            if not p1_done and evals + m > RHO_BOUND:
                m = RHO_BOUND - evals
            ys = y
            q = 1
            for _ in range(m):
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            evals += m
            k += m
            g = gcd(q, modulus)
            if g > 1:
                active = finish_with(g, replay=(x, ys, m))
                if active:
                    shrink(active)
        r <<= 1


def _process_jobs(jobs):
    while jobs:
        jobs.sort(key=lambda job: -job[0])
        group, jobs[:] = jobs[:GROUP], jobs[GROUP:]
        _process_group(group, jobs)


# ------------------------------------------------------------- stripping --
def _small_factor_gcds(nums):
    """gcd(x, PRIMORIAL) for each x, via a remainder tree when worthwhile."""
    if len(nums) < 24:
        return [gcd(x, PRIMORIAL) for x in nums]
    levels = [list(nums)]
    while len(levels[-1]) > 1:
        prev = levels[-1]
        levels.append([prev[i] * prev[i + 1] if i + 1 < len(prev) else prev[i]
                       for i in range(0, len(prev), 2)])
    rems = [PRIMORIAL % levels[-1][0]]
    for level in range(len(levels) - 2, -1, -1):
        rems = [rems[i >> 1] % node for i, node in enumerate(levels[level])]
    return [gcd(x, rem) for x, rem in zip(nums, rems)]


def _strip(x, g, out):
    """Divide every prime factor <= STRIP out of x into out; return rest.
    g = gcd(x, PRIMORIAL) holds each distinct such prime once."""
    rest = g
    for p in PRIMES:
        if p * p > rest:
            break
        if rest % p == 0:
            while x % p == 0:
                x //= p
                out.append(p)
            while rest % p == 0:
                rest //= p
            if rest == 1:
                break
    if rest > 1:
        # rest is prime: a composite rest would have a factor
        # <= sqrt(rest), which the loop above already tried.
        while x % rest == 0:
            x //= rest
            out.append(rest)
    return x


def solve(data):
    nums = data.split()
    if not nums:
        return ""
    count = int(nums[0])
    values = [int(tok) for tok in nums[1:1 + count]]
    unique = list(dict.fromkeys(values))
    outs = {x: [] for x in unique}
    jobs = []
    for x, g in zip(unique, _small_factor_gcds(unique)):
        rest = _strip(x, g, outs[x]) if g > 1 else x
        if rest > 1:
            _classify(rest, outs[x], jobs)
    _process_jobs(jobs)
    lines = {x: " ".join(map(str, sorted(out))) for x, out in outs.items()}
    return "\n".join(lines[x] for x in values) + "\n"


def main():
    try:
        names = [name for name in listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        out_path = "/output/" + name[:-3] + ".out"
        try:
            with open(out_path, "w") as fh:
                fh.write(result)
        except OSError:
            from os import makedirs
            makedirs("/output", exist_ok=True)
            with open(out_path, "w") as fh:
                fh.write(result)
    else:
        import sys
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
