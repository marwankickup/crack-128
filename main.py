import os
from math import gcd, isqrt


def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            start = i * i
            bs[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    return [i for i in range(limit + 1) if bs[i]]


def _chunks(primes, max_bits=1024):
    chunks = []
    cur = []
    prod = 1
    for p in primes:
        if cur and prod.bit_length() + p.bit_length() > max_bits:
            chunks.append((cur, prod))
            cur = []
            prod = 1
        cur.append(p)
        prod *= p
    if cur:
        chunks.append((cur, prod))
    return chunks


_ALL = _sieve(10000)
PRE = _chunks([p for p in _ALL if p <= 1000])
REST = _chunks([p for p in _ALL if p > 1000])
PRE_SQ = 1000 * 1000
FULL_SQ = 10000 * 10000

# Deterministic Miller-Rabin base sets, each proven for its range:
#   n < 4759123141        -> bases 2, 7, 61
#   n < 2152302898747     -> bases 2, 3, 5, 7, 11
#   n < 3474749660383     -> bases 2, 3, 5, 7, 11, 13
#   n < 2^64              -> bases 2, 325, 9375, 28178, 450775,
#                            9780504, 1795265022
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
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


def rho(n):
    _gcd = gcd
    c = 1
    m = 128
    while True:
        y = 2
        r = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                k += m
            r <<= 1
            if r > (1 << 24):
                g = n
                break
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _extract(n, chunks, out):
    _gcd = gcd
    for primes, prod in chunks:
        if n == 1:
            break
        p0 = primes[0]
        if p0 * p0 > n:
            break
        g = _gcd(n, prod)
        if g > 1:
            for p in primes:
                if g % p == 0:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    if n == 1:
                        break
    return n


def factorize(n):
    out = []
    n = _extract(n, PRE, out)
    if n > 1:
        if n < PRE_SQ or is_prime(n):
            out.append(n)
        else:
            n = _extract(n, REST, out)
            if n > 1:
                if n < FULL_SQ:
                    out.append(n)
                else:
                    stack = [n]
                    while stack:
                        m = stack.pop()
                        if m == 1:
                            continue
                        if m < FULL_SQ:
                            out.append(m)
                            continue
                        r = isqrt(m)
                        if r * r == m:
                            stack.append(r)
                            stack.append(r)
                            continue
                        if is_prime(m):
                            out.append(m)
                        else:
                            d = rho(m)
                            stack.append(d)
                            stack.append(m // d)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for f in os.listdir(in_dir):
        if f.endswith(".in"):
            name = f
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    n = nums[0]
    xs = nums[1:1 + n]
    cache = {}
    lines = []
    for x in xs:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factorize(x)))
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "wb") as fh:
        fh.write(("\n".join(lines) + "\n").encode())


if __name__ == "__main__":
    main()
