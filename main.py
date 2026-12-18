#!/usr/bin/env python3
"""Fastest pure-Python (stdlib only) factorer for integers < 2**62.

Pipeline per number:
  1. trial division by all primes <= 1000
  2. deterministic Miller-Rabin for < 2**64 (Sinclair base set)
  3. perfect-square shortcut (math.isqrt)
  4. limited Fermat search (catches close prime factors)
  5. Pollard p-1 stage 1, B1 = 10000, via C-accelerated pow(2, M, n)
  6. Pollard Rho, Brent cycle detection with batched gcd (batch 256),
     8-way unrolled inner loop, deterministic per-n polynomial seeds
     (splitmix64), restart on unlucky polynomials.

Hard composites are optionally fanned out over forked worker processes
(os.fork + pipes, stdlib only) when >= 2 CPUs are available and there
are >= 8 hard numbers; any failure falls back to the sequential path.
Set FACTOR_NO_PARALLEL=1 to force the sequential path.

I/O: argv[1] = input file (else stdin), argv[2] = output file (else stdout).
Input: first integer N, then N integers. Output: one line per integer,
prime factors in non-decreasing order, space separated, with multiplicity.
X = 1 defensively yields an empty line; X = 0 yields "0".
"""

import os
import sys
from math import gcd as _gcd
from math import isqrt as _isqrt

# --------------------------------------------------------------------------
# Small primes <= 1000 (sieve at import; trivial cost)
# --------------------------------------------------------------------------

def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * (((limit - start) // step) + 1)
    return [i for i in range(limit + 1) if bs[i]]


_SMALL_PRIMES = _sieve(1000)
# Primorial of the small primes: one gcd against it tells whether trial
# division can find anything at all, which skips the whole loop for the
# many inputs whose factors are all large.
_PRIMORIAL = 1
for _p in _SMALL_PRIMES:
    _PRIMORIAL *= _p
_MR_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
# Deterministic for n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

_MASK64 = (1 << 64) - 1


# --------------------------------------------------------------------------
# Primality
# --------------------------------------------------------------------------

def _is_prime(n):
    if n < 2:
        return False
    for p in _MR_SMALL:
        if n % p == 0:
            return n == p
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


# --------------------------------------------------------------------------
# Deterministic per-n seeds (splitmix64)
# --------------------------------------------------------------------------

def _sm64(x):
    x = (x + 0x9E3779B97F4A7C15) & _MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & _MASK64
    return x ^ (x >> 31)


# --------------------------------------------------------------------------
# Pollard Rho (Brent, batched gcd)
# --------------------------------------------------------------------------

def _pollard_rho(n):
    """Return a proper factor of composite n (n not divisible by small primes)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    gcd = _gcd
    state = (n ^ 0xA0761D6478BD642F) & _MASK64
    while True:
        state = _sm64(state)
        y = state % n
        state = _sm64(state)
        c = state % n
        if c == 0 or c == n - 2:
            c += 1
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        steps = 0
        failed = False
        while g == 1:
            x = y
            # Advance hare by r steps (no gcd work in this phase).
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            # Compare phase: batch-accumulate product of (x - y) mod n.
            k = 0
            while k < r and g == 1:
                ys = y
                steps = 256 if r - k > 256 else r - k
                ss = steps
                while ss >= 8:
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
                    d8 = x - y
                    q = q * (((d1 * d2) * (d3 * d4)) * ((d5 * d6) * (d7 * d8))) % n
                    ss -= 8
                while ss:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    ss -= 1
                g = gcd(q, n)
                k += 256
            r <<= 1
            if r > (1 << 19):
                # Unlucky polynomial (huge cycle mod the small factor);
                # restart with fresh seeds instead of grinding on.
                failed = True
                break
        if failed:
            continue
        if g == n:
            # Replay the last batch step by step to isolate the factor.
            g = 1
            yy = ys
            for _ in range(steps):
                yy = (yy * yy + c) % n
                g = gcd(x - yy if x >= yy else yy - x, n)
                if g > 1:
                    break
            if g == n or g == 1:
                continue
        return g


# --------------------------------------------------------------------------
# Pollard p-1 stage 1 (B1 = 10000), exponentiation runs in C via pow()
# --------------------------------------------------------------------------

_P1_M = None


def _p1_exponent():
    global _P1_M
    if _P1_M is None:
        B = 10000
        m = 1
        for p in _sieve(B):
            pp = p
            while pp * p <= B:
                pp *= p
            m *= pp
        _P1_M = m
    return _P1_M


def _pollard_p1(n):
    m = _p1_exponent()
    for base in (2, 3, 5):
        g = _gcd(pow(base, m, n) - 1, n)
        if 1 < g < n:
            return g
        if g == 1:
            return None
        # g == n: this base's order divides M modulo both factors; try next.
    return None


# --------------------------------------------------------------------------
# Limited Fermat search (close factors)
# --------------------------------------------------------------------------

def _fermat(n, limit=256):
    a = _isqrt(n) + 1
    for _ in range(limit):
        b2 = a * a - n
        b = _isqrt(b2)
        if b * b == b2:
            d = a - b
            if 1 < d < n:
                return d
            return None
        a += 1
    return None


# --------------------------------------------------------------------------
# Factor finding / full factorization
# --------------------------------------------------------------------------

def _find_factor(n):
    d = _fermat(n)
    if d is not None:
        return d
    d = _pollard_p1(n)
    if d is not None:
        return d
    return _pollard_rho(n)


def _factor_hard(m):
    """Factor composite m that has no prime factor <= 1000. Returns list."""
    out = []
    stack = [m]
    while stack:
        x = stack.pop()
        if x == 1:
            continue
        if _is_prime(x):
            out.append(x)
            continue
        r = _isqrt(x)
        if r * r == x:
            stack.append(r)
            stack.append(r)
            continue
        d = _find_factor(x)
        stack.append(d)
        stack.append(x // d)
    out.sort()
    return out


def _quick_phase(n):
    """Trial division + primality. Returns (small_factors, hard_rest_or_None)."""
    res = []
    m = n
    if _gcd(m, _PRIMORIAL) == 1:
        # No prime <= 1000 divides m: trial division would find nothing.
        if _is_prime(m):
            res.append(m)
            return res, None
        return res, m
    for p in _SMALL_PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            while m % p == 0:
                res.append(p)
                m //= p
            if m == 1:
                return res, None
    if m == 1:
        return res, None
    if _is_prime(m):
        res.append(m)
        return res, None
    return res, m


def factorize_one(n):
    if n == 1:
        return []
    if n == 0:
        return [0]
    if n < 0:
        return [-1] + factorize_one(-n)
    res, hard = _quick_phase(n)
    if hard is not None:
        res.extend(_factor_hard(hard))
        res.sort()
    return res


# --------------------------------------------------------------------------
# Optional fork-based parallelism over hard numbers
# --------------------------------------------------------------------------

def _parallel_hard(hard_items):
    """hard_items: list of (index, m). Returns {index: factors}. Raises on failure."""
    import pickle

    try:
        ncpu = len(os.sched_getaffinity(0))
    except Exception:
        ncpu = os.cpu_count() or 1
    workers = min(ncpu, 8, len(hard_items))
    if workers < 2 or not hasattr(os, "fork"):
        raise RuntimeError("parallel unavailable")
    chunks = [[] for _ in range(workers)]
    for i, item in enumerate(hard_items):
        chunks[i % workers].append(item)

    readers = []
    for chunk in chunks:
        rfd, wfd = os.pipe()
        pid = os.fork()
        if pid == 0:
            try:
                os.close(rfd)
                for rf, _pid in readers:
                    try:
                        os.close(rf)
                    except Exception:
                        pass
                res = [(idx, _factor_hard(m)) for idx, m in chunk]
                data = pickle.dumps(res, protocol=4)
                view = memoryview(data)
                while view:
                    written = os.write(wfd, view)
                    view = view[written:]
                os.close(wfd)
            except BaseException:
                os._exit(1)
            os._exit(0)
        os.close(wfd)
        readers.append((rfd, pid))

    results = {}
    ok = True
    for rfd, pid in readers:
        parts = []
        while True:
            block = os.read(rfd, 65536)
            if not block:
                break
            parts.append(block)
        os.close(rfd)
        _pid, status = os.waitpid(pid, 0)
        if status != 0:
            ok = False
            continue
        try:
            for idx, fac in pickle.loads(b"".join(parts)):
                results[idx] = fac
        except Exception:
            ok = False
    if not ok or len(results) != len(hard_items):
        raise RuntimeError("parallel worker failed")
    return results


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------

def solve_numbers(numbers):
    lines = [""] * len(numbers)
    hard_items = []
    partials = {}
    for i, x in enumerate(numbers):
        if x == 1:
            lines[i] = ""
        elif x == 0:
            lines[i] = "0"
        elif x < 0:
            lines[i] = " ".join(str(v) for v in factorize_one(x))
        else:
            res, hard = _quick_phase(x)
            partials[i] = res
            if hard is None:
                lines[i] = " ".join(str(v) for v in res)
            else:
                hard_items.append((i, hard))

    if hard_items:
        hard_results = None
        if len(hard_items) >= 8 and not os.environ.get("FACTOR_NO_PARALLEL"):
            try:
                hard_results = _parallel_hard(hard_items)
            except Exception:
                hard_results = None
        if hard_results is None:
            hard_results = {i: _factor_hard(m) for i, m in hard_items}
        for i, fac in hard_results.items():
            merged = partials[i] + fac
            merged.sort()
            lines[i] = " ".join(str(v) for v in merged)
    return lines


def main(argv):
    if len(argv) > 1:
        with open(argv[1], "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    ints = data.split()
    if not ints:
        return 0
    n = int(ints[0])
    values = [int(tok) for tok in ints[1:1 + n]] if n >= 0 else []
    if len(values) < n:
        values = [int(tok) for tok in ints[1:]]
    out = "\n".join(solve_numbers(values))
    if out:
        out += "\n"
    if len(argv) > 2:
        with open(argv[2], "w") as fh:
            fh.write(out)
    else:
        sys.stdout.write(out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
