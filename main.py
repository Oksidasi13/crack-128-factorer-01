import os
from math import gcd, isqrt, prod

# Primes below 1000, sieved at import time (fast, tiny).
def _sieve(limit):
    bs = bytearray(b"\x01") * limit
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i :: i] = b"\x00" * len(bs[i * i :: i])
    return [i for i in range(limit) if bs[i]]

SMALL = _sieve(1000)
# Primorial of the small primes: one C-level gcd strips every small
# factor at once instead of 168 Python-level trial divisions.
PRIMORIAL = prod(SMALL)

# Deterministic Miller-Rabin base sets by size.  The seven-base set is
# proven for every n < 2**64; smaller n need fewer bases.
BASES64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES32 = (2, 7, 61)                 # n < 2**32
BASES_MID = (2, 3, 5, 7, 11)         # n < 2152302898747
BASES_BIG = (2, 3, 5, 7, 11, 13, 17)  # n < 341550071728321


def is_prime(n):
    """Deterministic primality for n < 2**64 (n odd, no factor < 1000,
    or n itself small)."""
    if n < 4294967296:
        bases = BASES32
    elif n < 2152302898747:
        bases = BASES_MID
    elif n < 341550071728321:
        bases = BASES_BIG
    else:
        bases = BASES64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def rho(n):
    """Pollard-Brent: return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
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
                m = r - k
                if m > 128:
                    m = 128
                # Accumulate the gcd product, reducing mod n every
                # fourth step to save modular multiplications.
                full = m & ~3
                for _ in range(0, full, 4):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(m - full):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_into(n, out):
    """Append prime factors of n to out, unsorted.  n has no prime
    factor below 1000 unless n itself is small."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor_into(r, out)
        factor_into(r, out)
        return
    d = rho(n)
    factor_into(d, out)
    factor_into(n // d, out)


def strip_small(n, out):
    """Move prime factors below 1000 of n into out; return the rest."""
    while True:
        g = gcd(n, PRIMORIAL)
        if g == 1 or n == 1:
            return n
        for p in SMALL:
            if p * p > g:
                break
            while g % p == 0:
                out.append(p)
                n //= p
                g //= p
        if g > 1:
            # g is prime: a composite g would have a factor <= sqrt(g),
            # and every such prime was tried above.
            out.append(g)
            n //= g


def _primorial(limit):
    """Product of the primes below limit, by a product tree."""
    n = (limit + 1) // 2
    bs = bytearray(b"\x01") * n
    bs[0] = 0
    for i in range(3, isqrt(limit) + 1, 2):
        if bs[i // 2]:
            bs[i * i // 2 :: i] = b"\x00" * len(bs[i * i // 2 :: i])
    primes = [2] + [2 * i + 1 for i in range(1, n) if bs[i]]
    xs = [prod(primes[i : i + 64]) for i in range(0, len(primes), 64)]
    while len(xs) > 1:
        xs = [xs[i] * xs[i + 1] if i + 1 < len(xs) else xs[i]
              for i in range(0, len(xs), 2)]
    return xs[0]


def strip_medium(jobs):
    """jobs: factor_all job lists [index, n, factors, leftover] with
    composite leftover > 1.  Batch-strip prime factors below 30000:
    one primorial, reduced modulo the product of all leftovers, then
    one gcd per leftover (gcd(m, P) == gcd(m, P mod Prod) when m
    divides Prod)."""
    big_p = _primorial(30000)
    total = prod(job[3] for job in jobs)
    rest = big_p % total
    for job in jobs:
        m = job[3]
        g = gcd(m, rest)
        if g == 1:
            continue
        # Distinct prime factors of g (g is squarefree), then divide
        # each out of m completely.
        primes = []
        factor_into(g, primes)
        for p in set(primes):
            while m % p == 0:
                job[2].append(p)
                m //= p
        if m > 1 and is_prime(m):
            job[2].append(m)
            m = 1
        job[3] = m


def factor_all(nums):
    cache = {}
    lines = [None] * len(nums)
    jobs = []  # (index, n, factors, leftover)
    for i, n in enumerate(nums):
        if n in cache:
            lines[i] = cache[n]
            continue
        out = []
        left = strip_small(n, out)
        jobs.append([i, n, out, left])
    # Classify leftovers; collect composites for the batch strip.
    composites = []
    for job in jobs:
        left = job[3]
        if left == 1:
            continue
        if is_prime(left):
            job[2].append(left)
            job[3] = 1
        else:
            composites.append(job)
    if len(composites) >= 8:
        strip_medium(composites)
    for job in jobs:
        if job[3] > 1:
            factor_into(job[3], job[2])
        job[2].sort()
        line = " ".join(map(str, job[2]))
        cache[job[1]] = line
        lines[job[0]] = line
    # Fill duplicates that appeared before their first occurrence ran.
    for i, n in enumerate(nums):
        if lines[i] is None:
            lines[i] = cache[n]
    return lines


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    nums = [int(tok) for tok in data[1:]]
    lines = factor_all(nums)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
