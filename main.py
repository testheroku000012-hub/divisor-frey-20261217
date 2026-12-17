import os
from math import gcd, isqrt

# Deterministic Miller-Rabin bases, proven for every n < 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if p * p > n:
            return True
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
    """One nontrivial factor of composite n, Pollard-Brent with restarts."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:  # prime squares/powers skip rho entirely
        factor(root, out)
        factor(root, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    """Sum of all positive divisors of x, from its prime factorisation."""
    result, rest = 1, x
    for p in SMALL:
        if p * p > rest:
            break
        if rest % p == 0:
            term = 1
            while rest % p == 0:
                rest //= p
                term = term * p + 1
            result *= term
        if rest == 1:
            return result
    if rest > 1:
        primes = []
        factor(rest, primes)
        primes.sort()
        i = 0
        while i < len(primes):
            p, term = primes[i], 1
            while i < len(primes) and primes[i] == p:
                term = term * p + 1
                i += 1
            result *= term
    return result


def main():
    names = [f for f in os.listdir("/input") if f.endswith(".in")]
    cache = {}
    for name in names:
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
        count = int(data[0])
        lines = []
        for token in data[1 : 1 + count]:
            x = int(token)
            if x not in cache:
                cache[x] = sigma(x)
            lines.append(str(cache[x]))
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
