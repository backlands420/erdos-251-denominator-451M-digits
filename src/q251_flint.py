#!/usr/bin/env python3
"""Erdos #251, second program: q_min(I_N) via FLINT's fmpq_simplest_between (half-gcd based),
A_N from bit planes written by ./planes (primesieve), certificate by Farey parents in gmpy2.
Usage: q251_flint.py N planes_dir pN1"""
import sys, time, ctypes, hashlib, glob, os
import gmpy2
from gmpy2 import mpz
import flint  # loads the bundled libflint
LIB = glob.glob(os.path.join(os.path.dirname(flint.__file__), '..', 'python_flint.libs', 'libflint*.so*'))[0]
F = ctypes.CDLL(LIB)
slong = ctypes.c_long
class fmpq(ctypes.Structure):
    _fields_ = [('num', slong), ('den', slong)]
F.fmpz_set_ui_array.argtypes = [ctypes.POINTER(slong), ctypes.POINTER(ctypes.c_ulong), slong]
F.fmpz_get_ui_array.argtypes = [ctypes.POINTER(ctypes.c_ulong), slong, ctypes.POINTER(slong)]
F.fmpz_size.argtypes = [ctypes.POINTER(slong)]; F.fmpz_size.restype = slong
F.fmpq_init.argtypes = [ctypes.POINTER(fmpq)]
F.fmpq_simplest_between.argtypes = [ctypes.POINTER(fmpq)] * 3

def to_fmpz(ptr, x):
    x = mpz(x); assert x > 0
    n = (x.bit_length() + 63) // 64
    b = int(x).to_bytes(8 * n, 'little') if x.bit_length() < 4096 else gmpy2.to_binary(x)[2:].ljust(8 * n, b'\0')
    arr = (ctypes.c_ulong * n).from_buffer_copy(b[:8 * n])
    F.fmpz_set_ui_array(ptr, arr, n)

def from_fmpz(ptr):
    n = F.fmpz_size(ptr)
    arr = (ctypes.c_ulong * n)()
    F.fmpz_get_ui_array(arr, n, ptr)
    return mpz(int.from_bytes(bytes(arr), 'little'))

def mk(n, d):
    q = fmpq(); F.fmpq_init(ctypes.byref(q))
    g = gmpy2.gcd(n, d); n //= g; d //= g
    to_fmpz(ctypes.pointer(slong.from_buffer(q, 0)), n)
    to_fmpz(ctypes.pointer(slong.from_buffer(q, 8)), d)
    return q

def main():
    N = int(sys.argv[1]); pdir = sys.argv[2]; pN1 = int(sys.argv[3])
    t0 = time.time()
    A = mpz(0); k = 0
    while os.path.exists(f"{pdir}/plane_{k}.bin"):
        with open(f"{pdir}/plane_{k}.bin", 'rb') as f: A += mpz(int.from_bytes(f.read(), 'little')) << k
        k += 1
    tA = time.time() - t0
    C = 2 * (N * N + 4 * N + 6)
    Ln, Ld = 2 * A + pN1, mpz(1) << (N + 1)
    Un, Ud = A + C, mpz(1) << N
    l = mk(Ln, Ld); r = mk(Un, Ud); m = fmpq(); F.fmpq_init(ctypes.byref(m))
    t1 = time.time()
    F.fmpq_simplest_between(ctypes.byref(m), ctypes.byref(l), ctypes.byref(r))
    t2 = time.time()
    a = from_fmpz(ctypes.pointer(slong.from_buffer(m, 0))); b = from_fmpz(ctypes.pointer(slong.from_buffer(m, 8)))
    # Farey-parent certificate, exact integers only
    b1 = gmpy2.invert(a, b); a1 = (a * b1 - 1) // b; a2 = a - a1; b2 = b - b1
    ok = (gmpy2.gcd(a, b) == 1 and a * b1 - a1 * b == 1 and a2 * b1 - a1 * b2 == 1 and b1 > 0 and b2 > 0
          and a1 * Ld < Ln * b1 and Ln * b <= a * Ld and a * Ud <= Un * b and Un * b2 < a2 * Ud)
    t3 = time.time()
    s = gmpy2.digits(b)
    h = hashlib.sha256(s.encode()).hexdigest()[:16]
    print(f"FLINT N={N} p_N+1={pN1} planes={k} digits={len(s)} q_min={s[:20]}…{s[-20:]} sha16={h} bits={b.bit_length()} "
          f"certificate={'OK' if ok else 'FAIL'} times: A {tA:.1f}s simplest {t2-t1:.1f}s cert {t3-t2:.1f}s digits {time.time()-t3:.1f}s", flush=True)

main()
