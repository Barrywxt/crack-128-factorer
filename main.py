#!/usr/bin/env python3
"""Fastest Python factorer for batches of up to 128 integers below 2^62.

Optimised strategy (v2), pure standard library:

* One gcd against the primorial of the primes below 1000 (computed in C
  by math.gcd) replaces 168 Python-level trial divisions per number.
  When the gcd is > 1 it is squarefree, so factoring it by trial
  division names every small prime factor; each is then divided out
  with its full multiplicity.  A leftover below 1000**2 with no small
  factor is prime outright.
* A perfect-square check (math.isqrt, in C) before primality testing,
  and a cube check for composites, dispose of prime powers directly.
* Deterministic Miller-Rabin with size-gated proven base sets:
  (2, 7, 61) below 4,759,123,141; (2, 3, 5, 7, 11) below
  2,152,302,898,747; and Sinclair's seven bases
  (2, 325, 9375, 28178, 450775, 9780504, 1795265022), proven for all
  n < 2**64, above that.  Strong pseudoprimes to smaller sets are
  therefore judged exactly.
* Pollard's rho with Brent's cycle search for the remaining
  composites: deterministic polynomial x**2 + c (c = 1, 2, ... on the
  rare failure), differences accumulated into the gcd product in
  chunks of eight before reducing modulo n, one gcd per 128 steps,
  and a step-by-step backtrack when a block overshoots to gcd == n.
* Repeated inputs in a batch are answered from a cache.

I/O contract: read /input/<id>.in (the only file in /input) and write
/output/<id>.out.  If there is no such input file, fall back to
stdin -> stdout so the public sample check works by piping.  Seeds are
fixed, so two runs write identical bytes.
"""

import os
import sys
from math import cbrt, gcd, isqrt, prod

# The 168 primes below 1000.
SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)

# Product of the primes below 1000 (1380 bits).  gcd(n, PRIMORIAL) > 1
# iff n has a prime factor below 1000, and then the gcd is exactly the
# product of those distinct primes.
PRIMORIAL = prod(SMALL_PRIMES)


def _is_prime(n):
    """Deterministic primality for odd n coprime to SMALL_PRIMES, n > 61."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial factor of composite n, coprime to SMALL_PRIMES."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                block = 128 if r - k > 128 else r - k
                i = 0
                while i < block:
                    step = 8 if block - i > 8 else block - i
                    for _ in range(step):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                    i += step
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The collision was overshot inside the last block; replay
            # it one step at a time to isolate a proper factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1  # unlucky polynomial; try the next one
                continue
        return g


def _factor_big(n, out):
    """Append the prime factors of n (coprime to SMALL_PRIMES) to out."""
    if n == 1:
        return
    if n < 1000000:
        # No prime factor below 1000, and a composite would need one
        # at or below sqrt(n) < 1000.
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _factor_big(r, out)
        _factor_big(r, out)
        return
    if _is_prime(n):
        out.append(n)
        return
    # Composite: a prime cube is cheaper to spot than to split by rho.
    t = round(cbrt(n))
    for cand in (t - 1, t, t + 1):
        if cand > 1 and cand * cand * cand == n:
            _factor_big(cand, out)
            _factor_big(cand, out)
            _factor_big(cand, out)
            return
    d = _pollard_brent(n)
    _factor_big(d, out)
    _factor_big(n // d, out)


def factor(n):
    """Sorted list of prime factors of n, with multiplicity."""
    out = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g is squarefree; trial-dividing it names each small prime
        # factor of n exactly once.
        rest = g
        for p in SMALL_PRIMES:
            if p * p > rest:
                break
            if rest % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                rest //= p
                if rest == 1:
                    break
        if rest > 1:
            # The remaining cofactor of g is itself prime.
            p = rest
            while n % p == 0:
                out.append(p)
                n //= p
    if n > 1:
        _factor_big(n, out)
    out.sort()
    return out


def solve_text(text):
    nums = [int(tok) for tok in text.split()]
    if not nums:
        return ""
    values = nums[1 : 1 + nums[0]]
    cache = {}
    lines = []
    for v in values:
        line = cache.get(v)
        if line is None:
            line = " ".join(map(str, factor(v)))
            cache[v] = line
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join("/input", name), "r", encoding="utf-8") as fh:
            result = solve_text(fh.read())
        os.makedirs("/output", exist_ok=True)
        with open(
            os.path.join("/output", name[:-3] + ".out"), "w", encoding="utf-8"
        ) as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
