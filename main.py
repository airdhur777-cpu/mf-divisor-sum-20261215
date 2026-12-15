import os
from math import gcd, isqrt

# Sigma(n) for up to 128 inputs below 2^62: factor each n (trial division,
# deterministic Miller-Rabin, Pollard rho), then multiply prime-power sums.

# Primes below 1000 for trial division.
_sieve = bytearray(b"\x01") * 1000
SMALL = []
for _i in range(2, 1000):
    if _sieve[_i]:
        SMALL.append(_i)
        _sieve[_i * _i:: _i] = b"\x00" * len(_sieve[_i * _i:: _i])

# Bases proven to decide primality for every n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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
    """A nontrivial factor of composite n, by Pollard's rho (Brent)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    for c in range(1, 10000):
        y, r, q, g, ys = 2, 1, 1, 1, 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:  # backtrack step by step through the last block
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        # This constant cycled without a factor; try the next one.
    raise ArithmeticError(n)


def sigma(x):
    """Sum of all positive divisors of x, from its prime factorization."""
    factors = {}
    n = x
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            factors[p] = e
    # (value, exponent multiplier); a perfect square recurses on its root
    # with doubled exponents instead of sending rho after a large factor.
    stack = [(n, 1)] if n > 1 else []
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        s = isqrt(m)
        if s * s == m:
            stack.append((s, mult * 2))
        else:
            d = rho(m)
            stack.append((d, mult))
            stack.append((m // d, mult))
    total = 1
    for p, e in factors.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    names = os.listdir("/input") if os.path.isdir("/input") else []
    if names:
        with open("/input/" + names[0], "rb") as f:
            data = f.read()
    else:  # local testing fallback; grading always provides /input
        import sys
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    cache = {}
    out = []
    for x in nums[1:1 + nums[0]]:
        if x not in cache:
            cache[x] = sigma(x)
        out.append(str(cache[x]))
    text = "\n".join(out) + "\n"
    if names:
        out_name = names[0][:-3] + ".out" if names[0].endswith(".in") else names[0] + ".out"
        with open("/output/" + out_name, "w") as f:
            f.write(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
