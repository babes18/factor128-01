import os
import math

# primes below 3000 by a tiny sieve, and their product for batch gcd extraction
_sieve = bytearray(b"\x01") * 3000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 55):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
PRIMES = [i for i in range(3000) if _sieve[i]]
PRIMORIAL = math.prod(PRIMES)


def is_prime(n):
    # n has no prime factor below 3000
    if n < 9000000:
        return n > 1
    # deterministic Miller-Rabin base sets by size (Sorenson-Webster bounds;
    # the last set decides every n < 2^64)
    if n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a % n == 0:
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


def brent(n):
    # Pollard's rho, Brent cycle search, gcd batched over 64 steps;
    # differences are accumulated 8 at a time before reducing mod n.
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
                step = r - k
                if step > 64:
                    step = 64
                for _ in range(step >> 3):
                    for _ in range(8):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                for _ in range(step & 7):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = math.gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor_into(n, out):
    # append prime factors of n (n >= 2, no factor below 3000) to out
    if n == 1:
        return
    r = math.isqrt(n)
    if r * r == n:
        factor_into(r, out)
        factor_into(r, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = brent(n)
    factor_into(d, out)
    factor_into(n // d, out)


def factor(n):
    out = []
    # strip factors of two
    twos = (n & -n).bit_length() - 1
    if twos:
        out.extend([2] * twos)
        n >>= twos
    if n == 1:
        return out
    # extract distinct small prime factors below 3000 in one gcd
    g = math.gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
        if g > 1:
            # remaining g is a single prime below 3000
            while n % g == 0:
                out.append(g)
                n //= g
    if n > 1:
        factor_into(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        ans = cache.get(x)
        if ans is None:
            ans = " ".join(map(str, factor(x)))
            cache[x] = ans
        lines.append(ans)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")


if __name__ == "__main__":
    main()
