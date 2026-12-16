"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for the mix these tests draw (primes, smooth numbers,
squares, prime powers, a few hard semiprimes):
  * strip prime factors up to 100 by trial division;
  * perfect squares are factored through their root (a squared large
    prime would otherwise cost a full Pollard rho walk);
  * deterministic Miller-Rabin for < 2^64 (Sinclair's seven bases), so
    strong pseudoprimes to small base sets are still caught;
  * Pollard rho in Brent's form with batched gcd, retrying with the
    next polynomial constant whenever a walk ends without a factor
    (x^2 + 1 from 2 does that on some inputs).
Everything is deterministic: same input, same bytes out.
"""
import os
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
         59, 61, 67, 71, 73, 79, 83, 89, 97)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # n is odd, > 97, and coprime to every prime up to 97 here.
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    # One nontrivial factor of composite n.  Brent's cycle search,
    # gcd batched 128 steps at a time; a fresh constant whenever a
    # walk collapses onto n itself or runs implausibly long.
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = y
        x = y
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def factor(n, mult, out):
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out[p] = out.get(p, 0) + e * mult
            if n == 1:
                return
    if n == 1:
        return
    s = isqrt(n)
    if s * s == n:
        factor(s, mult * 2, out)
        return
    # Prime cubes (and other exact cubes) descend through the root
    # too; the float estimate only nominates candidates, exactness
    # is decided by cubing them back.
    r = round(n ** (1 / 3))
    for t in (r - 1, r, r + 1):
        if t > 1 and t * t * t == n:
            factor(t, mult * 3, out)
            return
    if is_prime(n):
        out[n] = out.get(n, 0) + mult
        return
    d = rho(n)
    factor(d, mult, out)
    factor(n // d, mult, out)


def sigma(n, cache):
    v = cache.get(n)
    if v is None:
        fac = {}
        factor(n, 1, fac)
        v = 1
        for p, e in fac.items():
            t = 1
            s = 1
            for _ in range(e):
                t *= p
                s += t
            v *= s
        cache[n] = v
    return v


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    cache = {}
    lines = [str(sigma(int(x), cache)) for x in data[1:]]
    with open(os.path.join(out_dir, name.rsplit(".", 1)[0] + ".out"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
