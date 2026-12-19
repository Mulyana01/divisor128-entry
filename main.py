"""128 Big Numbers Divisor Sum: Fastest Python: sigma(X) for up to 128 integers X < 2^62.

Reads the single case file in /input/<id>.in and writes answers to
/output/<id>.out (falls back to stdin/stdout when /input is absent).

Method: strip small factors with batched-gcd trial division, deterministic
Miller-Rabin for < 2^64, perfect-power shortcuts, then Pollard-Brent rho.
Hard leftovers are factored four at a time with a combined-modulus
(CRT) Brent search: one Python iteration advances every walker's
sequence at once, and a batched gcd against the combined modulus
reveals whichever component found a factor.
"""

import os
from math import gcd, isqrt

_PRIMES = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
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

# Chunks of consecutive primes whose product stays below 2^62, so one
# gcd per chunk tests the whole chunk for a factor.  The first chunk
# (primes up to 47) is tested before Miller-Rabin; the rest only for
# numbers already known composite.
def _make_chunks():
    chunks = []
    prod = 1
    group = []
    for p in _PRIMES:
        if prod * p >= 1 << 62:
            chunks.append((prod, group))
            prod = 1
            group = []
        prod *= p
        group.append(p)
    if group:
        chunks.append((prod, group))
    return chunks


_CHUNKS = _make_chunks()
_FIRST = _CHUNKS[0]           # primes 3..47
_REST = _CHUNKS[1:]           # primes 53..997


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor <= 47)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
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


def _extract(n, fac, chunk):
    """Divide out of n every prime factor from one chunk; record in fac."""
    prod, group = chunk
    g = gcd(n, prod)
    if g == 1:
        return n
    for p in group:
        if g % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = fac.get(p, 0) + e
            if n == 1:
                break
    return n


def _rho_single(n, c):
    """One Pollard-Brent attempt with polynomial x^2 + c from y = 2.

    Returns a proper factor, or None if this polynomial's cycle closes
    without one (or runs absurdly long), so the caller can retry.
    """
    y = 2
    r = 1
    while r <= 1 << 21:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r:
            ys = y
            m = 256 if r - k > 256 else r - k
            q = 1
            for _ in range(m):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            if g > 1:
                if g < n:
                    return g
                # Backtrack step by step to attribute the factor.
                for _ in range(m):
                    ys = (ys * ys + c) % n
                    g = gcd(x - ys, n)
                    if g > 1:
                        return g if g < n else None
                return None
            k += m
        r <<= 1
    return None


def _rho(n):
    """A proper factor of composite n, retrying other constants."""
    c = 1
    while True:
        g = _rho_single(n, c)
        if g is not None:
            return g
        c += 1


def _rho_batch(ns):
    """Factor several hard leftovers at once via a combined modulus.

    ns holds 2..4 distinct odd composites.  Returns a dict mapping each
    n to a proper factor, or None where the x^2 + 1 walk failed for
    that component (caller retries it alone with another constant).
    """
    res = {}
    rem = list(ns)
    mod = 1
    for n in rem:
        mod *= n
    y = 2
    r = 1
    while rem and r <= 1 << 21:
        x = y
        for _ in range(r):
            y = (y * y + 1) % mod
        k = 0
        while k < r and rem:
            ys = y
            m = 256 if r - k > 256 else r - k
            q = 1
            for _ in range(m):
                y = (y * y + 1) % mod
                q = q * (x - y) % mod
            g = gcd(q, mod)
            k += m
            if g == 1:
                continue
            still = []
            for n in rem:
                gi = gcd(g, n)
                if gi == 1:
                    still.append(n)
                elif gi < n:
                    res[n] = gi
                else:
                    # This component's whole n divides the batch
                    # product: backtrack its own walk to see whether
                    # a proper factor appeared first.
                    xi = x % n
                    yi = ys % n
                    found = None
                    for _ in range(m):
                        yi = (yi * yi + 1) % n
                        gg = gcd(xi - yi, n)
                        if gg > 1:
                            found = gg
                            break
                    res[n] = found if found is not None and found < n else None
            rem = still
            if rem:
                mod = 1
                for n in rem:
                    mod *= n
                x %= mod
                y %= mod
        r <<= 1
    for n in rem:  # ran past the round cap: let the caller retry alone
        res[n] = None
    return res


def _perfect_power(n):
    """(base, exponent) if n is a perfect square or cube, else None."""
    r = isqrt(n)
    if r * r == n:
        return r, 2
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            return cand, 3
    return None


def _complete(n, fac, mult):
    """Fully factor n (odd, no factor <= 997 unless prime), adding
    exponents times mult into fac."""
    if n == 1:
        return
    if _is_prime(n):
        fac[n] = fac.get(n, 0) + mult
        return
    pp = _perfect_power(n)
    if pp is not None:
        _complete(pp[0], fac, mult * pp[1])
        return
    d = _rho(n)
    _complete(d, fac, mult)
    _complete(n // d, fac, mult)


def _sigma_from_fac(fac):
    total = 1
    for p, e in fac.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def solve(xs):
    """sigma(x) for each x in xs, in order."""
    cache = {}
    pending = []  # (x, fac, leftover) needing rho
    out = [0] * len(xs)
    slot = {}
    for i, x in enumerate(xs):
        if x in cache:
            out[i] = cache[x]
            continue
        if x in slot:
            slot[x].append(i)
            continue
        slot[x] = [i]
        fac = {}
        n = x
        e2 = (n & -n).bit_length() - 1
        if e2:
            fac[2] = e2
            n >>= e2
        if n > 1:
            n = _extract(n, fac, _FIRST)
        if n == 1:
            cache[x] = _sigma_from_fac(fac)
            continue
        if n < 2809 or _is_prime(n):  # no factor <= 47, so < 53^2 is prime
            fac[n] = fac.get(n, 0) + 1
            cache[x] = _sigma_from_fac(fac)
            continue
        for chunk in _REST:
            n = _extract(n, fac, chunk)
            if n == 1:
                break
        if n == 1:
            cache[x] = _sigma_from_fac(fac)
            continue
        if n < 1009 * 1009 or _is_prime(n):
            # Trial division covered every prime <= 997, so a leftover
            # below 1009^2 cannot be composite.
            fac[n] = fac.get(n, 0) + 1
            cache[x] = _sigma_from_fac(fac)
            continue
        pp = _perfect_power(n)
        if pp is not None:
            _complete(pp[0], fac, pp[1])
            cache[x] = _sigma_from_fac(fac)
            continue
        pending.append((x, fac, n))

    # Batch-factor the hard leftovers, largest first, four at a time.
    leftovers = sorted({n for _, _, n in pending}, reverse=True)
    split = {}
    for i in range(0, len(leftovers), 4):
        group = leftovers[i:i + 4]
        if len(group) == 1:
            split[group[0]] = _rho(group[0])
        else:
            for n, g in _rho_batch(group).items():
                split[n] = g
            # Retry failures alone, starting from the next constant.
            for n in group:
                if split[n] is None:
                    c = 2
                    while split[n] is None:
                        split[n] = _rho_single(n, c)
                        c += 1
    for x, fac, n in pending:
        d = split[n]
        _complete(d, fac, 1)
        _complete(n // d, fac, 1)
        cache[x] = _sigma_from_fac(fac)

    for x, idxs in slot.items():
        v = cache[x]
        for i in idxs:
            out[i] = v
    return out


def main():
    try:
        names = [nm for nm in os.listdir("/input") if nm.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = os.read(0, 1 << 20)
    ints = list(map(int, data.split()))
    xs = ints[1:1 + ints[0]] if ints else []
    text = "\n".join(map(str, solve(xs)))
    if text:
        text += "\n"
    if name is not None:
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(text.encode())
    else:
        os.write(1, text.encode())


if __name__ == "__main__":
    main()
