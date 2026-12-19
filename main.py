#!/usr/bin/env python3
"""Sigma(X) for up to 128 integers below 2^62.

Strategy: strip small prime factors with batched gcds, decide primality
with deterministic Miller-Rabin for 64-bit inputs, split perfect powers
directly, and factor any remaining hard composite with Pollard's rho
(Brent's cycle search, batched gcd). Sigma then follows from the prime
factorisation by multiplicativity.
"""

import os
import sys
from math import gcd, isqrt


def _small_prime_chunks(limit=1000):
    """Primes up to `limit`, grouped so each group's product fits in 62 bits.

    One gcd(n, group_product) then tests every prime in the group at once,
    in C, instead of a Python-level modulo per prime.
    """
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    chunks = []
    product = 1
    group = []
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        if product > (1 << 62) // p:
            chunks.append((product, tuple(group)))
            product = p
            group = [p]
        else:
            product *= p
            group.append(p)
    if group:
        chunks.append((product, tuple(group)))
    return chunks


_CHUNKS = _small_prime_chunks()

# Deterministic Miller-Rabin bases for every n < 2^64 (Sinclair's set).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Exact primality for n < 2^64."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    # Write n - 1 = d * 2^s with d odd.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial factor of composite n.

    Brent's variant of Pollard rho: the walk y -> y^2 + c (mod n) is
    compared against checkpoints x taken at doubling intervals, and the
    differences are multiplied into one accumulator so a single gcd per
    batch of 128 steps reveals a factor. If a batch overshoots (gcd comes
    back as n itself) the last batch is replayed step by step; if even
    that closes without a factor, retry with the next constant c.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > 128:
                    steps = 128
                for _ in range(steps):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Replay the final batch one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


_cache = {}


def _sigma(x):
    """Sum of all positive divisors of x (2 <= x < 2^62), with caching."""
    cached = _cache.get(x)
    if cached is not None:
        return cached
    n = x
    factors = {}

    # Strip prime factors up to 1000, one gcd per chunk. Once the chunk's
    # smallest prime squared exceeds what is left, the remainder is prime
    # (any composite remainder would need a factor from an earlier chunk).
    for product, primes in _CHUNKS:
        if n == 1:
            break
        if primes[0] * primes[0] > n:
            factors[n] = factors.get(n, 0) + 1
            n = 1
            break
        if gcd(n, product) == 1:
            continue
        for p in primes:
            if n % p == 0:
                exponent = 0
                while n % p == 0:
                    n //= p
                    exponent += 1
                factors[p] = exponent
                if n == 1:
                    break

    # Whatever remains has only prime factors above 1000. Split it with a
    # work stack: squares and cubes directly, primes via Miller-Rabin,
    # and anything else via Pollard-Brent.
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if _is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        # Perfect cube? A float cube root lands within a few units of the
        # true root at this size; nudge it to exactness and check.
        root = int(m ** (1.0 / 3.0)) + 2
        while root * root * root > m:
            root -= 1
        while (root + 1) ** 3 <= m:
            root += 1
        if root * root * root == m:
            stack.extend((root, root, root))
            continue
        divisor = _pollard_brent(m)
        stack.append(divisor)
        stack.append(m // divisor)

    # Sigma is multiplicative: prod over p^e of (p^(e+1) - 1) / (p - 1).
    result = 1
    for p, exponent in factors.items():
        if exponent == 1:
            result *= p + 1
        else:
            result *= (p ** (exponent + 1) - 1) // (p - 1)
    _cache[x] = result
    return result


def _solve(data):
    """Parse 'N followed by N integers' and return one sigma per line."""
    numbers = data.split()
    if not numbers:
        return b""
    count = int(numbers[0])
    values = numbers[1:1 + count]
    if len(values) < count:
        values = numbers[1:]
    lines = [str(_sigma(int(value))) for value in values]
    return ("\n".join(lines) + "\n").encode() if lines else b""


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    case = None
    if os.path.isdir(input_dir):
        names = sorted(name for name in os.listdir(input_dir)
                       if name.endswith(".in"))
        if names:
            case = names[0]
    if case is None:
        sys.stdout.buffer.write(_solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(input_dir, case), "rb") as handle:
        answer = _solve(handle.read())
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, case[:-3] + ".out"), "wb") as handle:
        handle.write(answer)


if __name__ == "__main__":
    main()
