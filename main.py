#!/usr/bin/env python3
"""Fastest Python factorer: prime factors of up to 128 integers < 2^62.

Reads /input/<id>.in (or $MAKEFUN_INPUT_DIR) and writes /output/<id>.out
(or $MAKEFUN_OUTPUT_DIR). With no input file present it falls back to
stdin -> stdout, which is how the listing's sample is tried locally.

Method, tuned for least CPU time:
  * Small factors (primes <= 1000) are stripped with a single gcd against
    their primorial instead of 168 trial divisions; the gcd's own factors
    are then read off by trial division that stops as soon as it is used up.
  * Perfect squares / cubes are split with isqrt / a float cube root.
  * Primality is deterministic Miller-Rabin: bases 2, 7, 61 below
    4,759,123,141 and the known 7-base set below 2^64 above it. A composite
    usually fails on the first base, so hard numbers pay for one powmod.
  * Remaining composites are split with Pollard's rho (Brent's cycle
    search, batched gcd). Up to five composites are run at once packed
    into one integer by the Chinese remainder theorem: one squaring of
    the packed value advances every walk, and each walk's batched gcd is
    recovered with a single mod per batch. That shares the Python-level
    loop overhead across the hard numbers in a test, which is where the
    time goes. A lone composite uses the same Brent search unpacked.
  * Duplicate inputs and repeated subproblems are factored once.
"""
import os
import sys
from math import gcd, isqrt, prod

PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
    571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
    653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
    853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
    947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = prod(PRIMES)
BATCH = 128          # Brent steps between gcd checks
CHUNK = 5            # composites packed into one CRT walk
R_CAP = 1 << 22      # give up on a polynomial past this Brent phase


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n has no factor <= 1000)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def seed(n, attempt):
    """SplitMix64 of n, so each polynomial is deterministic but decorrelated."""
    z = (n + 0x9E3779B97F4A7C15 * (attempt + 1)) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
    return z ^ (z >> 31)


def plain_factor(n, attempt):
    """One nontrivial factor of composite n via Brent's Pollard rho.

    Returns 0 if this polynomial should be abandoned (caller retries with
    the next attempt number).
    """
    s = seed(n, attempt)
    y = s % n
    c = 1 + (s >> 20) % 1000003
    r = 1
    while r <= R_CAP:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        done = 0
        while done < r:
            ys = y
            q = 1
            lim = BATCH if r - done > BATCH else r - done
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            if g > 1:
                if g < n:
                    return g
                for _ in range(lim):
                    ys = (ys * ys + c) % n
                    g = gcd(x - ys, n)
                    if 1 < g < n:
                        return g
                    if g == n:
                        return 0
                return 0
            done += BATCH
        r <<= 1
    return 0


def batch_factor(ns, attempts):
    """One nontrivial factor for each composite in ns (0 = retry).

    The walks are packed by CRT into a single residue modulo prod(ns):
    squaring the packed value advances every walk at once, and the
    batched product of differences packs the same way, so each walk's
    gcd is recovered per batch with one mod. Moduli must be pairwise
    coprime; a shared factor is itself a factor and is reported first.
    """
    k = len(ns)
    found = [None] * k
    for i in range(k):
        for j in range(i + 1, k):
            g = gcd(ns[i], ns[j])
            if g > 1:
                if g < ns[i]:
                    found[i] = g
                if g < ns[j]:
                    found[j] = g
    alive = [i for i in range(k) if found[i] is None]
    if len(alive) == 1:
        i = alive[0]
        found[i] = plain_factor(ns[i], attempts[i])
        return found
    if not alive:
        return found

    cs = [0] * k
    ys = [0] * k
    for i in alive:
        s = seed(ns[i], attempts[i])
        ys[i] = s % ns[i]
        cs[i] = 1 + (s >> 20) % 1000003

    def pack(idxs):
        mod = 1
        for i in idxs:
            mod *= ns[i]
        x = 0
        c = 0
        for i in idxs:
            e = mod // ns[i]
            e = e * pow(e, -1, ns[i]) % mod
            x += ys[i] * e
            c += cs[i] * e
        return mod, x % mod, c % mod

    mod, x_packed, c_packed = pack(alive)
    r = 1
    while alive and r <= R_CAP:
        x0 = x_packed
        for _ in range(r):
            x_packed = (x_packed * x_packed + c_packed) % mod
        done = 0
        resolved = []
        while done < r:
            ys_packed = x_packed
            q = 1
            lim = BATCH if r - done > BATCH else r - done
            for _ in range(lim):
                x_packed = (x_packed * x_packed + c_packed) % mod
                q = q * (x_packed - x0) % mod
            for i in alive:
                if found[i] is not None:
                    continue
                n = ns[i]
                g = gcd(q % n, n)
                if g == 1:
                    continue
                if g < n:
                    found[i] = g
                else:
                    # Both prime factors divided some difference in this
                    # batch: replay it step by step for this walk alone.
                    yv = ys_packed % n
                    xv = x0 % n
                    c = cs[i]
                    found[i] = 0
                    for _ in range(lim):
                        yv = (yv * yv + c) % n
                        g = gcd(xv - yv, n)
                        if 1 < g < n:
                            found[i] = g
                            break
                        if g == n:
                            break
                resolved.append(i)
            done += BATCH
            if len(resolved) == len(alive):
                break
        if resolved:
            survivors = []
            for i in alive:
                if found[i] is None:
                    ys[i] = x_packed % ns[i]
                    survivors.append(i)
            alive = survivors
            if alive:
                mod, x_packed, c_packed = pack(alive)
        r <<= 1
    for i in alive:
        found[i] = 0
    return found


def strip_small(x):
    """Split x into (small prime factors <= 1000, remaining cofactor)."""
    factors = []
    g = gcd(x, PRIMORIAL)
    if g > 1:
        gg = g
        for p in PRIMES:
            if gg == 1:
                break
            if p * p > gg:
                p = gg  # what is left of the gcd is itself prime
                gg = 1
            elif gg % p:
                continue
            else:
                gg //= p
            if p == 2:
                t = (x & -x).bit_length() - 1
                factors.extend([2] * t)
                x >>= t
            else:
                while x % p == 0:
                    x //= p
                    factors.append(p)
    return factors, x


def solve(xs):
    results = {}
    hard = []            # [roots, m, attempt]; m composite, no factor <= 1000
    prime_cache = {}
    split_cache = {}

    def process(roots, m):
        """Classify cofactor m (no prime factor <= 1000) for each root."""
        stack = [m]
        while stack:
            v = stack.pop()
            if v == 1:
                continue
            if v <= 1000000:
                # No factor <= 1000 and sqrt(v) <= 1000, so v is prime.
                for root in roots:
                    results[root].append(v)
                continue
            r = isqrt(v)
            if r * r == v:
                stack.append(r)
                stack.append(r)
                continue
            # A cube root <= 1000 would already have been stripped, so the
            # cube check can only pay off above 1000**3.
            cube = 0
            if v > 1000000000:
                cr = round(v ** (1.0 / 3.0))
                for cand in (cr - 1, cr, cr + 1):
                    if cand > 1 and cand * cand * cand == v:
                        cube = cand
                        break
            if cube:
                stack.extend((cube, cube, cube))
                continue
            prime = prime_cache.get(v)
            if prime is None:
                prime = prime_cache[v] = is_prime(v)
            if prime:
                for root in roots:
                    results[root].append(v)
            else:
                hard.append([roots, v, 0])

    for x in dict.fromkeys(xs):
        factors, m = strip_small(x)
        results[x] = factors
        process([x], m)

    while hard:
        chunk = []
        while hard and len(chunk) < CHUNK:
            roots, m, attempt = hard.pop()
            if m in split_cache:
                f = split_cache[m]
                process(roots, f)
                process(roots, m // f)
                continue
            for item in chunk:
                if item[1] == m:
                    item[0].extend(roots)
                    break
            else:
                chunk.append([roots, m, attempt])
        if not chunk:
            continue
        if len(chunk) == 1:
            roots, m, attempt = chunk[0]
            f = plain_factor(m, attempt)
            found = [f]
        else:
            found = batch_factor([it[1] for it in chunk],
                                   [it[2] for it in chunk])
        for (roots, m, attempt), f in zip(chunk, found):
            if f:
                split_cache[m] = f
                process(roots, f)
                process(roots, m // f)
            else:
                hard.append([roots, m, attempt + 1])

    return [" ".join(map(str, sorted(results[x]))) for x in xs]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
        if not data:
            return
    nums = list(map(int, data.split()))
    if not nums:
        return
    xs = nums[1:1 + nums[0]]
    text = "\n".join(solve(xs)) + "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
