"""Sum of positive divisors for up to 128 integers below 2^62.

Factorises each number with deterministic Miller-Rabin for 64-bit
integers plus Pollard's rho (Brent's variant, batched gcd), then
multiplies out sigma from the prime exponents. Reads the single
/input/<id>.in file (stdin locally), writes /output/<id>.out.
"""

import math
import os
import random
import sys

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n: int, rng: random.Random) -> int:
    if n % 2 == 0:
        return 2
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 128
        g = 1
        r = 1
        q = 1
        x = 0
        ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g


def _factor(n: int, rng: random.Random, out: dict) -> None:
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = _rho(n, rng)
    _factor(d, rng, out)
    _factor(n // d, rng, out)


def sigma(n: int, rng: random.Random) -> int:
    # Strip small factors first so Pollard's rho only sees the hard core.
    if n == 1:
        return 1
    factors = {}
    for p in _SMALL:
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    if n > 1:
        _factor(n, rng, factors)
    result = 1
    for p, e in factors.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(data: bytes) -> str:
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count]
    rng = random.Random(0xC0FFEE)
    return "\n".join(str(sigma(v, rng)) for v in values) + "\n"


def main() -> None:
    files = []
    if os.path.isdir("/input"):
        files = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    if files:
        name = files[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
