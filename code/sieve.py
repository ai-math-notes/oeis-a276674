#!/usr/bin/env python3
"""
OEIS A276674: Numbers n such that x - lambda(x) = n has no solution,
where lambda(x) is Carmichael's reduced totient function (A002322).

Uses the Exact Search Bound Theorem (Round 1):
For n > 1, every solution x to x - lambda(x) = n satisfies x <= 2n,
EXCEPT when n = p^(a-1) (p odd prime, a >= 2) and x = p^a = p*n.
"""

import math
import time
from collections import Counter

OEIS_FIRST_55 = [
    21, 28, 45, 46, 51, 64, 65, 77, 82, 85, 91, 106, 111, 126, 129,
    133, 136, 148, 155, 166, 172, 175, 185, 189, 205, 208, 209, 217,
    221, 225, 231, 232, 235, 237, 244, 247, 267, 273, 274, 276, 286,
    291, 298, 305, 316, 319, 326, 333, 339, 341, 358, 362, 364, 365, 371
]

def build_sieve(N: int):
    t0 = time.time()
    M = 2 * N
    spf = list(range(M + 1))
    for i in range(2, int(M ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, M + 1, i):
                if spf[j] == j:
                    spf[j] = i

    lam = [0] * (M + 1)
    lam[1] = 1
    hit = bytearray(N + 1)
    first_witness = [0] * (N + 1)

    for x in range(2, M + 1):
        p = spf[x]
        y = x
        pk = 1
        while y % p == 0:
            y //= p
            pk *= p
        if p == 2:
            lpk = 1 if pk == 2 else (2 if pk == 4 else pk // 4)
        else:
            lpk = (pk // p) * (p - 1)
        lx = lpk if y == 1 else math.lcm(lpk, lam[y])
        lam[x] = lx
        v = x - lx
        if 1 <= v <= N:
            hit[v] = 1
            if first_witness[v] == 0:
                first_witness[v] = x

    # Mark odd prime powers n = p^(a-1) <= N (covered by x = p^a = p*n)
    for p in range(3, N + 1):
        if spf[p] == p:
            q = p
            while q <= N:
                hit[q] = 1
                if first_witness[q] == 0:
                    first_witness[q] = p * q
                q *= p

    terms = [n for n in range(1, N + 1) if not hit[n]]
    elapsed = time.time() - t0
    return terms, hit, spf, lam, first_witness, elapsed

def factorize(n: int, spf: list[int]):
    f = []
    while n > 1:
        p = spf[n]
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        f.append((p, e))
    return f

def fmt_factor(n: int, spf: list[int]) -> str:
    return " * ".join(f"{p}^{e}" if e > 1 else f"{p}" for p, e in factorize(n, spf))

def main():
    N = 1_000_000
    terms, hit, spf, lam, first_witness, elapsed = build_sieve(N)
    print(f"Sieve N={N} completed in {elapsed:.2f}s")

    # 1. OEIS verification
    first_55 = [n for n in terms if n <= 371]
    assert first_55 == OEIS_FIRST_55, f"Mismatch! got {first_55}"
    print(f"OEIS A276674 first 55 terms (n <= 371): EXACT MATCH!")

    # 2(a). Counts, density, odd/even ratio at N = 10^3, 10^4, 10^5, 10^6
    print("\n=== (a) Growth & Parity ===")
    print(f"{'N':>9} | {'#A(N)':>8} | {'#A/N':>8} | {'#A/(N/lnN)':>10} | {'odd':>8} | {'even':>8} | {'odd%':>6}")
    for lim in (1_000, 10_000, 100_000, 1_000_000):
        sub = [n for n in terms if n <= lim]
        tot = len(sub)
        odd = sum(1 for n in sub if n & 1)
        ev = tot - odd
        print(f"{lim:9d} | {tot:8d} | {tot/lim:8.5f} | {tot/(lim/math.log(lim)):10.4f} | {odd:8d} | {ev:8d} | {100*odd/tot:5.1f}%")

    # 2(b). Factorization types & survival rates up to N = 10^6
    print("\n=== (b) Prime Factorization Types (n <= 10^6) ===")
    tset = set(terms)
    odd_primes = [p for p in range(3, N + 1) if spf[p] == p]

    # c*p survival rates for c = 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15
    print("--- c*p (p odd prime, c*p <= 10^6) ---")
    for c in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15):
        ps = [p for p in odd_primes if c * p <= N and p != c]
        in_a = sum(1 for p in ps if not hit[c * p])
        # Also split by p mod 4 and p mod 3
        p1m4 = [p for p in ps if p % 4 == 1]
        p3m4 = [p for p in ps if p % 4 == 3]
        in_1m4 = sum(1 for p in p1m4 if not hit[c * p])
        in_3m4 = sum(1 for p in p3m4 if not hit[c * p])
        print(f"  {c:2d}*p: {in_a:6d}/{len(ps):6d} ({100*in_a/len(ps):5.2f}%) | p=1(4): {100*in_1m4/len(p1m4):5.2f}% | p=3(4): {100*in_3m4/len(p3m4):5.2f}%")

    # General shapes of n <= N: pq (odd distinct primes), p^2*q (odd distinct), 2^m*p, 2^m*k
    print("--- General factorization shapes (n <= 10^6) ---")
    shape_tot = Counter()
    shape_in = Counter()
    for n in range(4, N + 1):
        fac = factorize(n, spf)
        if len(fac) == 1:
            if fac[0][0] == 2:
                sh = "2^m"
            else:
                sh = "p^a (odd)"
        elif fac[0][0] == 2:
            if len(fac) == 2 and fac[1][1] == 1:
                sh = "2^m * p"
            elif len(fac) == 2:
                sh = "2^m * p^a (a>=2)"
            else:
                sh = "2^m * composite_odd"
        else:
            if len(fac) == 2 and fac[0][1] == 1 and fac[1][1] == 1:
                sh = "p*q (odd)"
            elif len(fac) == 2 and sorted(e for _, e in fac) == [1, 2]:
                sh = "p^2*q (odd)"
            elif len(fac) == 3 and all(e == 1 for _, e in fac):
                sh = "p*q*r (odd)"
            else:
                sh = "other odd composite"
        shape_tot[sh] += 1
        if not hit[n]:
            shape_in[sh] += 1

    for sh in ["2^m", "2^m * p", "2^m * p^a (a>=2)", "2^m * composite_odd",
               "p*q (odd)", "p^2*q (odd)", "p*q*r (odd)", "other odd composite"]:
        tot = shape_tot[sh]
        inn = shape_in[sh]
        print(f"  {sh:22s}: {inn:7d} / {tot:7d} ({100*inn/tot:5.2f}%)")

    # Check powers of 2 specifically
    p2_in = [2**m for m in range(1, 20) if 2**m <= N and not hit[2**m]]
    print(f"  Powers of 2 in A (<= 10^6): {p2_in}")

    # 2(c). Residue class bias for ODD terms (and EVEN terms)
    print("\n=== (c) Residue Class Bias of Odd Terms (n <= 10^6) ===")
    odd_terms = [n for n in terms if n & 1]
    even_terms = [n for n in terms if not (n & 1)]
    for mod in (3, 4, 8, 12, 24):
        c_odd = Counter(n % mod for n in odd_terms)
        items = ", ".join(f"{r}:{c_odd[r]}({100*c_odd[r]/len(odd_terms):.1f}%)" for r in sorted(c_odd))
        print(f"  odd mod {mod:2d}: {items}")
    for mod in (4, 8, 12):
        c_ev = Counter(n % mod for n in even_terms)
        items = ", ".join(f"{r}:{c_ev[r]}({100*c_ev[r]/len(even_terms):.1f}%)" for r in sorted(c_ev))
        print(f"  evn mod {mod:2d}: {items}")

    # 2(d). Long chains 2^m * k and 3^m * k
    print("\n=== (d) Longest Chains 2^m * k (k odd) and 3^m * k (3 ∤ k) in A (<= 10^6) ===")
    # 2^m * k (m >= 1)
    chains2 = []
    for k in range(3, N // 4 + 1, 2):
        m = 1
        while (k << m) <= N and not hit[k << m]:
            m += 1
        length = m - 1
        if length >= 5:
            max_m = int(math.log2(N // k))
            full = (length == max_m)
            chains2.append((length, full, k, max_m))
    chains2.sort(key=lambda t: (-t[0], t[2]))
    print(f"  2^m * k chains with length >= 5: total {len(chains2)} (top 15):")
    for length, full, k, max_m in chains2[:15]:
        brk = "FULL" if full else f"breaks at m={length+1}, x={first_witness[k<<(length+1)]} ({fmt_factor(first_witness[k<<(length+1)], spf)})"
        print(f"    k={k:7d} ({fmt_factor(k, spf):15s}): len={length:2d}/{max_m:2d} | {brk}")

    # Also check Riesel 509203 (2*509203 > 10^6, so check small m=0? No, 2k > 10^6)
    # 3^m * k (m >= 1, gcd(k, 3) = 1, k odd vs even)
    chains3 = []
    for k in range(1, N // 9 + 1):
        if k % 3 == 0:
            continue
        m = 1
        val = 3 * k
        while val <= N and not hit[val]:
            m += 1
            val *= 3
        length = m - 1
        if length >= 4:
            max_m = 0
            v = 3 * k
            while v <= N:
                max_m += 1
                v *= 3
            full = (length == max_m)
            chains3.append((length, full, k, max_m))
    chains3.sort(key=lambda t: (-t[0], t[2]))
    print(f"  3^m * k chains with length >= 4: total {len(chains3)} (top 15):")
    for length, full, k, max_m in chains3[:15]:
        val_brk = k * (3 ** (length + 1))
        brk = "FULL" if full else f"breaks at m={length+1} ({val_brk}), x={first_witness[val_brk]} ({fmt_factor(first_witness[val_brk], spf)})"
        print(f"    k={k:7d} ({fmt_factor(k, spf):15s}): len={length:2d}/{max_m:2d} | {brk}")

    # Check 2p survival rate as p grows in windows!
    print("\n=== Survival rate of 2p, 3p, 5p, 4p, 6p by decade of p ===")
    for c in (2, 3, 4, 5, 6):
        row = []
        for lo, hi in [(100, 1000), (1000, 10000), (10000, 50000), (50000, 150000)]:
            ps = [p for p in odd_primes if lo <= p <= hi and c * p <= N]
            if not ps:
                continue
            in_a = sum(1 for p in ps if not hit[c * p])
            row.append(f"[{lo},{hi}]:{100*in_a/len(ps):.1f}%")
        print(f"  {c}*p: " + " | ".join(row))

if __name__ == "__main__":
    main()
