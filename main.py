# Sum of divisors sigma(X) for up to 128 integers below 2^62.
# Trial division by small primes, deterministic Miller-Rabin for
# 64-bit integers, then Pollard's rho (Brent) for what is left.
import os
from math import gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


PRIMES = small_primes()
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Bases that decide primality for every integer below 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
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


def rho(n):
    """One nontrivial factor of composite n (Brent, batched gcd)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, g, m = 2, 1, 1, 256
        while g == 1:
            x, q = y, 1
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(m if r - k > m else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:  # batch overshot: replay it one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this polynomial closed without a factor; retry


def factor(n, out):
    if n == 1:
        return
    if gcd(n, PRIMORIAL) > 1:
        for p in PRIMES:
            if p * p > n:  # nothing left to find: n itself is prime
                out[n] = out.get(n, 0) + 1
                return
            while n % p == 0:
                out[p] = out.get(p, 0) + 1
                n //= p
            if n == 1:
                return
    elif n < 1000000:  # no prime factor up to 1000, so prime
        out[n] = out.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        factor(root, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    factors = {}
    factor(x, factors)
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            data = fh.read()
    else:  # local run: stdin in, stdout out
        import sys

        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    cache, lines = {}, []
    for x in nums[1 : 1 + nums[0]] if nums else []:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    text = "\n".join(lines) + ("\n" if lines else "")
    if names:
        os.makedirs(out_dir, exist_ok=True)
        out = os.path.join(out_dir, names[0][:-3] + ".out")
        with open(out, "w") as fh:
            fh.write(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
