"""Checker, streaming version for large N: same sieve (primes.py logic), same A_N limb method
(qmin.A_of) applied to consecutive chunks, then qmin.qmin_fast + certificate. Usage: run_big.py N"""
import sys, time, math, hashlib, random
import numpy as np, gmpy2
from gmpy2 import mpz
import qmin
from primes import small_sieve

def prime_segments(limit, seg=1 << 24):
    base = small_sieve(int(math.isqrt(limit)) + 1)
    yield np.array([2], dtype=np.int64)
    oddbase = base[base > 2]
    lo = 3
    while lo <= limit:
        hi = min(lo + 2 * seg, limit + 2)
        cnt = (hi - lo) // 2
        mark = np.ones(cnt, dtype=bool)
        for p in oddbase:
            p = int(p)
            if p * p >= lo + 2 * cnt: break
            start = max(p * p, ((lo + p - 1) // p) * p)
            if start % 2 == 0: start += p
            mark[(start - lo) // 2::p] = False
        nums = lo + 2 * np.nonzero(mark)[0].astype(np.int64)
        yield nums[nums <= limit]
        lo += 2 * cnt

N = int(sys.argv[1]); T0 = time.time()
lim = int((N + 1) * (math.log(N + 1) + math.log(math.log(N + 1)))) + 1
A = mpz(0); got = 0; buf = []; nb = 0; CH = 1 << 24; last = None; pN1 = None; samples = []
random.seed(N)
for seg in prime_segments(lim):
    need = N - got
    if need > 0:
        take = seg[:need]; buf.append(take); nb += len(take); got += len(take)
        if len(take) and random.random() < 0.02: samples.append(int(take[len(take) // 2]))
        if nb >= CH or got == N:
            ch = np.concatenate(buf); A = (A << len(ch)) + qmin.A_of(ch, len(ch)); buf = []; nb = 0
            last = int(ch[-1])
        seg = seg[len(take):]
    if got == N and len(seg):
        pN1 = int(seg[0]); break
assert got == N and pN1 is not None
assert gmpy2.next_prime(last) == pN1
assert all(gmpy2.is_prime(s) for s in samples)
print(f"N={N}: A_N built in {time.time()-T0:.1f}s; p_N={last}, p_(N+1)={pN1}, next_prime(p_N)==p_(N+1) ok, {len(samples)} sampled primes ok", flush=True)
t0 = time.time()
cand, how, cert, scanned, (tr, ts) = qmin.qmin_fast(A, N, pN1, verbose=True)
a, b = cand; s = b.digits(10); h = hashlib.sha256(s.encode('ascii')).hexdigest()[:16]
print(f"N = {N}\n  p_(N+1) = {pN1}\n  q_min digits = {len(s)}\n  first20 = {s[:20]}\n  last20  = {s[-20:]}\n  sha256[:16] = {h}\n  bits(q_min) = {b.bit_length()}\n  found as: {how}; {scanned} single Euclid steps scanned after the jump")
print("  CERTIFIED (Farey parents)" if cert else "  NOT CERTIFIED")
print(f"  times: reduce {tr:.1f}s, scan+cert {ts:.1f}s, total {time.time()-T0:.1f}s", flush=True)
