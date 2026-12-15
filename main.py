"""Sigma(x), the sum of all positive divisors, for up to 128 x < 2^62.

A primorial gcd strips prime factors <= 1000, deterministic
Miller-Rabin (proven below 2^64) finds primes, Pollard-Brent with
batch gcd splits composites, and sigma is the product of
(p^(e+1)-1)/(p-1). Deterministic, stdlib only.
"""
from math import gcd, isqrt
from os import environ, listdir

sieve = bytearray(b"\1") * 1001
sieve[0:2] = b"\0\0"
for i in range(2, 32):
    if sieve[i]:
        sieve[i * i :: i] = b"\0" * len(sieve[i * i :: i])
PRIMES = [i for i in range(2, 1001) if sieve[i]]
PRIMORIAL = 1
for p in PRIMES:
    PRIMORIAL *= p
del sieve, i, p
_cache = {}


def small_factors(g):
    """Distinct prime factors of g (all <= 1000), cached by g."""
    hit = _cache.get(g)
    if hit is not None:
        return hit
    out, rest = [], g
    for p in PRIMES:
        if p * p > rest:
            break
        if rest % p == 0:
            out.append(p)
            rest //= p
            if rest == 1:
                break
    if rest > 1:
        out.append(rest)
    _cache[g] = out = tuple(out)
    return out


def is_prime(n):
    """Deterministic Miller-Rabin for odd n with no factor <= 1000."""
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:  # Sinclair's seven bases, proven below 2^64
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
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


def brent(n):
    """One nontrivial factor of composite n (Pollard-Brent)."""
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        x = ys = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(256, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g != n:
            return g
        while True:  # batch overshot: replay it step by step
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g != n:
            return g
        c += 2  # degenerate polynomial for this n; next constant


def factor(n, out):
    """Append the prime factors of n (all > 1000) to out."""
    if n == 1:
        return
    if n < 1018081 or is_prime(n):
        out.append(n)
        return
    s = isqrt(n)
    if s * s == n:
        sub = []
        factor(s, sub)
        out += sub + sub
        return
    d = brent(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    n, factors = x, []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in small_factors(g):
            while n % p == 0:
                factors.append(p)
                n //= p
    factor(n, factors)
    factors.sort()
    ans, i = 1, 0
    while i < len(factors):
        p, e = factors[i], 0
        while i < len(factors) and factors[i] == p:
            i += 1
            e += 1
        ans *= (p ** (e + 1) - 1) // (p - 1)
    return ans


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(e for e in listdir(in_dir) if e.endswith(".in"))
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read().split()
    cache, lines = {}, []
    for token in data[1 : 1 + int(data[0])]:
        x = int(token)
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines) + "\n")


main()
