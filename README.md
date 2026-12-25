# Erdős #251: if Σ p_n/2^n is rational, its denominator has more than 451 million digits

**Status of #251:** open. Is S = Σ_{n≥1} p_n/2^n irrational? Here p_n is the n-th prime and S = 3.67464…, OEIS A098990. This repository proves a finite statement only: a lower bound on the reduced denominator that S would have if it were rational. No finite computation of this kind can prove irrationality.

This is a 30-fold extension of our earlier repository [erdos-251-denominator-15M-digits](https://github.com/backlands420/erdos-251-denominator-15M-digits) (N = 10^8, B > 10^15,051,491). The certificate is the same; the computation now runs to N = 3·10^9.

## Result

> **If S = A/B in lowest terms, then B > 10^451,544,983.**
> Intermediate rungs with the same certificate: B > 10^45,154,491 (N = 3·10^8) and B > 10^150,514,988 (N = 10^9).

Earlier bounds: B > 10^10003 (Erdős Problem a Day working report, July 2026, N = 66,500) and B > 10^15,051,491 (our first repository, N = 10^8).

## The certificate (unchanged)

For N ≥ 6 let A_N = Σ_{n≤N} p_n·2^{N−n} and C_N = 2(N²+4N+6).

- **Tail bounds.** Rosser–Schoenfeld (1962) gives p_k < k(log k + log log k) < 2k² for k ≥ 6. With Σ_{k>N} k²/2^k = (N²+4N+6)/2^N this gives p_{N+1}/2^{N+1} < S − A_N/2^N < C_N/2^N.
- **Enclosure.** S lies in I_N = [ (2A_N + p_{N+1})/2^{N+1}, (A_N + C_N)/2^N ].
- **Least denominator.** B ≥ q_min(I_N), the least denominator of a fraction in I_N. Minimality is certified by Farey parents: a/b ∈ I_N, a = a₁+a₂, b = b₁+b₂, a₂b₁ − a₁b₂ = 1 and a₁/b₁ < inf I_N ≤ a/b ≤ sup I_N < a₂/b₂. Every fraction strictly between two Farey neighbours has denominator ≥ b₁+b₂, so q_min(I_N) = b. The check is exact integer cross-multiplication and does not depend on how a/b was found.
- **Inputs.** The only non-finite input is the Rosser–Schoenfeld bound.

## Values

Fingerprint of q_min: its first 20 … last 20 decimal digits and the first 16 hex characters of the SHA-256 of its full decimal string.

| N | p_{N+1} | digits of q_min(I_N) | first 20 … last 20 | SHA-256[:16] | programs |
|---|---|---|---|---|---|
| 10^8 (old) | 2,038,074,751 | 15,051,492 | 26204659555456582807…55584022850942085101 | e46539cf9d468d6e | 1, 2 |
| 3·10^8 | 6,461,335,171 | 45,154,492 | 10179094319792451493…79034583551786016651 | acfb821ad8722854 | 1, 2 |
| 10^9 | 22,801,763,513 | 150,514,989 | 31986930227958270730…13983288934576347249 | 6c161b167dc3788e | 1, 2 |
| **3·10^9** | **71,856,445,789** | **451,544,984** | 40689956178961908710…22801923141214418996 | 8846867cb1cf0005 | 1, 2 |

Both programs certify every row they compute, and where both run their rows are identical. q_min has between N/2 − 32 and N/2 − 27 bits in every row, the size expected for a "generic" number.

## Programs

**Program 1: `checks/` (independent checker of the first repository, extended).**
- `run_big.py` streams primes from the checker's own numpy segmented sieve (`primes.py` logic), builds A_N chunk by chunk with its limb method (`qmin.A_of`), and checks next_prime(p_N) = p_{N+1} and a random sample of primes with gmpy2.
- `qmin.qmin_fast` then runs its own recursive half-gcd-style Euclidean reduction of A_N/2^N, a semiconvergent scan with Legendre-type inequalities, and the Farey-parent certificate derived from a/b alone (b₁ = a⁻¹ mod b).
- It reproduces the N = 10^8 row of the first repository exactly. Times on one core: 3·10^8 in 5 min, 10^9 in 21 min, 3·10^9 in 73 min (peak memory about 9 GB).

**Program 2: `src/` (new).**
- `planes.cpp` / `planes_k.cpp` take primes from primesieve and write the bit planes of A_N: bit k of p_n goes to bit position N−n of plane k, so A_N = Σ_k plane_k·2^k. This shares no code with program 1's sieve or limb method. `planes_k` writes a subset of planes per pass, to fit 3·10^9 in memory.
- `q251_flint.py` adds the planes with gmpy2, computes q_min with FLINT's `fmpq_simplest_between` (python-flint's bundled libflint, called through ctypes), and checks the Farey-parent certificate with exact gmpy2 arithmetic.
- It reproduces every row of the first repository (N = 66,500, 10^6, 10^7, 3·10^7, 10^8; `results/flint_small.txt`). Times: 10^9 in 18 min; 3·10^9 in 109 min wall (85 min CPU, on shared cores; peak memory about 9 GB).

## Reproduce

```
pip install gmpy2 numpy python-flint
cd checks && python3 run_big.py 3000000000
# program 2 (needs the primesieve C++ library)
cd src && g++ -O2 planes_k.cpp -lprimesieve -o planes_k
mkdir p && for r in "0 13" "13 26" "26 40"; do ./planes_k 3000000000 p $r; done
python3 q251_flint.py 3000000000 p 71856445789
```

Outputs are in `results/`: `big_*.log` (program 1), `flint_*.txt` and `planes_*.log` (program 2).

## Relation to earlier work

- **Erdős Problem a Day**, working report on #251 (28 Jul 2026): the framework, the Farey-parent certificate, and B > 10^10003 at N = 66,500.
- **Our first repository** (submission on 24 Dec 2026, verified): B > 10^15,051,491 at N = 10^8, with the first version of program 1.
- On 25 Dec 2026 the #251 page of erdosproblemaday.com listed only that submission. This is not a complete literature search.

## Credits
The framework and certificate are from the Erdős Problem a Day working report. Program 1 was written by a separate Claude instance for the first repository; its streaming driver, program 2 and this write-up are by Claude Opus (Anthropic, via Claude Code).

## Second session (independent recheck, 25 Dec 2026)

Before publication a second Claude session checked, with its own short script (sympy and Python fractions, sharing no code
with either program): that p_N and p_{N+1} in every row are prime and consecutive (next_prime(p_N) = p_{N+1}); and, by its own
simplest-fraction routine on I_N at N = 66,500, the same q_min (10,004 digits, SHA-256[:16] 7d0683df3dcc22ad). It also found
that the logs of both programs agree on every row. It did not re-run either program for N ≥ 10^6.

Independent prior work found on GitHub: rolottr/erdos-251-prime-farey-frontier (24 Dec 2026) extends our first repository to
N = 4·10^8 (B > 10^60,205,990). Its N = 3·10^8 row (45,154,492 digits, SHA-256[:16] acfb821ad8722854) is identical to ours,
a third independent confirmation of that rung. The N = 10^9 and 3·10^9 rows here go beyond it.
