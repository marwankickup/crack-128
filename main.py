# Crack 128: factor up to 128 integers below 2^62 into primes, fast.
# Strategy: batch trial division by every prime up to 10000 through one
# primorial gcd per number (then a primorial-tree descent to name the
# primes found), deterministic Miller-Rabin for 64-bit integers,
# perfect-power and close-factor shortcuts, then Pollard-Brent rho.
# Everything is deterministic: repeated runs write identical bytes.
import os
from math import gcd, isqrt

# ---- primes up to 10000 (bytearray sieve) ----
def _sieve(n):
    bs = bytearray(b"\x01") * (n + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if bs[i]:
            start = i * i
            bs[start:n + 1:i] = b"\x00" * ((n - start) // i + 1)
    return [i for i in range(2, n + 1) if bs[i]]

PRIMES = _sieve(20000)
TD_BOUND = 10000
TD_PRIMES = [p for p in PRIMES if p <= TD_BOUND]

# Pollard p-1 stage 1, solo and chunked: the exponent lcm(1..5000) is
# applied in prime-range chunks with a gcd after each chunk, so a
# factor whose p-1 is smooth at a small bound is found after only part
# of the exponent. Built lazily on first use.
_P1_CHUNKS = None

def p1_chunks():
    global _P1_CHUNKS
    if _P1_CHUNKS is None:
        chunks = []
        cur = 1
        limit = 100
        for p in PRIMES:
            if p > 5000:
                break
            if p > limit:
                chunks.append(cur)
                cur = 1
                limit *= 5
            pe = p
            while pe * p <= 5000:
                pe *= p
            cur *= pe
        chunks.append(cur)
        _P1_CHUNKS = chunks
    return _P1_CHUNKS

def pminus1(n):
    a = 2
    for e in p1_chunks():
        a = pow(a, e, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            return None
    return None

# ---- primorial tree over PRIMES: node = (product, left, right); a leaf
# has right None and left = the prime itself. ----
def _build_tree(primes):
    nodes = [(p, p, None) for p in primes]
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes) - 1, 2):
            a, b = nodes[i], nodes[i + 1]
            nxt.append((a[0] * b[0], a, b))
        if len(nodes) % 2:
            nxt.append(nodes[-1])
        nodes = nxt
    return nodes[0]

TREE = _build_tree(TD_PRIMES)

def _strip(n, g, node, out):
    # g = gcd(n, node product), already known > 1 on entry below the root.
    if node[2] is None:
        p = node[1]
        while n % p == 0:
            n //= p
            out.append(p)
        return n
    left, right = node[1], node[2]
    gl = gcd(g, left[0])
    if gl > 1:
        n = _strip(n, gl, left, out)
        g //= gl  # remaining small-prime part of g lives in the right half
        if g == 1:
            return n
    gr = gcd(g, right[0])
    if gr > 1:
        n = _strip(n, gr, right, out)
    return n

def strip_small(n, out):
    """Divide every prime factor <= TD_BOUND out of n, appending to out."""
    g = gcd(n, TREE[0])
    if g == 1:
        return n
    return _strip(n, g, TREE, out)

# ---- deterministic Miller-Rabin for n < 2^64 ----
def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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

# ---- perfect powers: returns (root, exponent) or None ----
def power_root(m):
    r = isqrt(m)
    if r * r == m:
        return r, 2
    r = round(m ** (1.0 / 3.0))
    while (r + 1) ** 3 <= m:
        r += 1
    while r ** 3 > m:
        r -= 1
    if r ** 3 == m:
        return r, 3
    return None

# ---- Fermat probe for close factor pairs ----
def fermat(m, cap):
    a = isqrt(m) + 1
    for _ in range(cap):
        b2 = a * a - m
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None

# ---- Pollard-Brent rho: returns a proper factor or None ----
def brent(n, c):
    y = 2
    r = 1
    q = 1
    g = 1
    ys = y
    x = y
    steps = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        steps += r
        if steps > 3000000:
            return None
        k = 0
        while k < r and g == 1:
            ys = y
            lim = 128 if r - k > 128 else r - k
            done = 0
            while done < lim:
                if lim - done >= 8:
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                    done += 8
                else:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    done += 1
            g = gcd(q, n)
            k += lim
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
    if 1 < g < n:
        return g
    return None

def split_one(n):
    """Find one proper factor of composite n (deterministic retries)."""
    c = 1
    while True:
        d = brent(n, c)
        if d is not None:
            return d
        c += 1

# ---- CRT-packed Brent rho on a pair: one walk modulo N = a*b tracks
# both component walks at once, because (x*x+c) mod N reduces to the
# same step modulo each factor. The batch gcd against N splits
# whichever component has collided; the Brent schedule (r, k) carries
# on across a split, only the modulus shrinks. A component whose
# sub-batch gcd is its whole modulus is backtracked step by step on
# its own modulus; one that still fails, or outlasts the step budget,
# falls back to the single-number Brent above. ----
def _backtrack_comp(v, xv, ysv, lim, c):
    yb = ysv
    for _ in range(lim):
        yb = (yb * yb + c) % v
        g = gcd(xv - yb, v)
        if 1 < g < v:
            return g
    return None

def packed_pair(a, b):
    N = a * b
    c = 1
    y = 2
    q = 1
    r = 1
    steps = 0
    ra = None
    rb = None
    act_a = True
    act_b = True
    while (act_a or act_b) and steps < 250000:
        x = y
        for _ in range(r):
            y = (y * y + c) % N
        steps += r
        k = 0
        while k < r and (act_a or act_b):
            ys = y
            lim = 128 if r - k > 128 else r - k
            done = 0
            while done < lim:
                if lim - done >= 8:
                    y = (y * y + c) % N
                    d1 = x - y
                    y = (y * y + c) % N
                    d2 = x - y
                    y = (y * y + c) % N
                    d3 = x - y
                    y = (y * y + c) % N
                    d4 = x - y
                    y = (y * y + c) % N
                    d5 = x - y
                    y = (y * y + c) % N
                    d6 = x - y
                    y = (y * y + c) % N
                    d7 = x - y
                    y = (y * y + c) % N
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % N
                    done += 8
                else:
                    y = (y * y + c) % N
                    q = q * (x - y) % N
                    done += 1
            steps += lim
            g = gcd(q, N)
            if g > 1:
                if act_a:
                    ga = gcd(g, a)
                    if ga == a:
                        ra = _backtrack_comp(a, x % a, ys % a, lim, c)
                        act_a = False
                    elif ga > 1:
                        ra = ga
                        act_a = False
                if act_b:
                    gb = gcd(g, b)
                    if gb == b:
                        rb = _backtrack_comp(b, x % b, ys % b, lim, c)
                        act_b = False
                    elif gb > 1:
                        rb = gb
                        act_b = False
                if act_a and not act_b:
                    N = a
                    y %= N
                    x %= N
                    q = 1
                elif act_b and not act_a:
                    N = b
                    y %= N
                    x %= N
                    q = 1
                elif act_a and act_b:
                    q = 1
            k += lim
        r <<= 1
    return ra, rb

def factor_all(xs):
    """Factor every distinct x; returns {x: sorted prime factors}.
    Remainders from all numbers share one worklist, so the rho stage
    pairs composites across the whole batch."""
    results = {}
    work = []
    for x in dict.fromkeys(xs):
        out = []
        m = strip_small(x, out)
        results[x] = out
        if m > 1:
            work.append((x, m))
    split_cache = {}
    p1_cache = {}
    fermat_cache = {}
    prime_cache = {}
    while work:
        pool = []
        nxt = []
        for x, w in work:
            if w == 1:
                continue
            if w < TD_BOUND * TD_BOUND:
                results[x].append(w)
                continue
            wp = prime_cache.get(w)
            if wp is None:
                wp = is_prime(w)
                prime_cache[w] = wp
            if wp:
                results[x].append(w)
                continue
            pr = power_root(w)
            if pr is not None:
                root, e = pr
                nxt.extend([(x, root)] * e)
                continue
            if w > (1 << 40):
                if w not in fermat_cache:
                    fermat_cache[w] = fermat(w, 200)
                d = fermat_cache[w]
                if d is not None and 1 < d < w:
                    nxt.append((x, d))
                    nxt.append((x, w // d))
                    continue
            if w > (1 << 52):
                if w not in p1_cache:
                    p1_cache[w] = pminus1(w)
                d = p1_cache[w]
                if d is not None:
                    nxt.append((x, d))
                    nxt.append((x, w // d))
                    continue
            pool.append((x, w))
        work = nxt
        if pool:
            uniq = sorted({w for _, w in pool},
                          key=lambda v: -v.bit_length())
            splits = {}
            for v in uniq:
                if v in split_cache:
                    splits[v] = split_cache[v]
            rest = [v for v in uniq if v not in splits]
            for i in range(0, len(rest) - 1, 2):
                a, b = rest[i], rest[i + 1]
                da, db = packed_pair(a, b)
                splits[a] = da if da is not None else split_one(a)
                splits[b] = db if db is not None else split_one(b)
            if len(rest) % 2:
                v = rest[-1]
                splits[v] = split_one(v)
            split_cache.update(splits)
            for x, w in pool:
                d = splits[w]
                work.append((x, d))
                work.append((x, w // d))
    for out in results.values():
        out.sort()
    return results

def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for fn in sorted(os.listdir(indir)):
        if fn.endswith(".in"):
            name = fn
            break
    if name is None:
        name = sorted(os.listdir(indir))[0]
    with open(os.path.join(indir, name), "rb") as fh:
        data = fh.read()
    nums = [int(tok) for tok in data.split()]
    xs = nums[1:1 + nums[0]] if nums else []
    results = factor_all(xs)
    lines = [" ".join(map(str, results[x])) for x in xs]
    outname = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(outdir, outname), "wb") as fh:
        fh.write(("\n".join(lines) + "\n").encode())

if __name__ == "__main__":
    main()
