#!/usr/bin/env python3
"""
Round 4 analysis for OEIS A276674:
1. Semiprime overflow (x = p*q in (N, 2N] with gcd(p-1, q-1) = 2) vs internal & total collisions
   across N = 10^4, 10^5, 10^6, 4*10^6.
2. Full overflow(N) vs excess(N) breakdown by omega(x) and most-collided values.
3. Special-shape survival tests up to N = 4*10^6:
   - Balanced odd semiprimes p+2 < q < 1.5*p (verify 100% gcd(x, lam(x)) = 1!)
   - Even 2*q (Banks-Luca direct lambda analogue)
   - p^2 * q (fixed p = 3, 5)
   - Coprime-to-small-primes n (gcd(n, 2*3*5*7*11) = 1)
4. Critical Wall A test: measure S_cyc(Y) / log(Y) on odd cyclic numbers k <= 2*10^5
   to see whether averaging sigma(lam(k))/lam(k) * A/phi(A) over cyclic k decays or grows!
"""

import math
import time
from collections import Counter
from sieve import build_sieve, factorize, fmt_factor


def test_overflow_and_collisions():
    N_max = 4_000_000
    M_max = 2 * N_max
    t0 = time.time()
    _, hit, spf, lam, _, elapsed = build_sieve(N_max)
    print(f"[N=4*10^6] build_sieve completed in {elapsed:.2f}s")

    # Helper to check if x is odd semiprime p*q (p<q) with gcd(p-1,q-1)=2
    def is_gcd2_semiprime(x):
        if (x & 1) == 0:
            return False
        p = spf[x]
        if p == x:
            return False
        q = x // p
        if q <= p or spf[q] != q:
            return False
        return math.gcd(p - 1, q - 1) == 2

    print("\n=== 1. Semiprime (gcd(p-1,q-1)=2) Overflow vs Collisions ===")
    print(f"{'N':>9} | {'#A(N)/N':>7} | {'ovf_tot':>8} | {'sp_ovf':>7} | {'sp_in':>7} | {'sp_int_col':>10} | {'int/sp_ovf':>10} | {'sp_all_col':>10} | {'pi(N)':>7}")
    for N in (10_000, 100_000, 1_000_000, 4_000_000):
        # Count multiplicity of all v = x - lam(x) <= N (from x <= 2N, plus odd prime powers)
        mult_all = [0] * (N + 1)
        mult_sp = Counter()
        ovf_tot = 0
        sp_ovf = 0
        sp_in = 0
        # x <= 2N
        for x in range(2, 2 * N + 1):
            v = x - lam[x]
            if 1 <= v <= N:
                mult_all[v] += 1
                if x > N:
                    ovf_tot += 1
                if is_gcd2_semiprime(x):
                    mult_sp[v] += 1
                    sp_in += 1
                    if x > N:
                        sp_ovf += 1
        # Add odd prime powers n = p^(a-1) <= N with x = p*n > 2N (actually all p^a > N count in ovf_tot!)
        # Note: for p^a <= 2N, already counted above. For p^a > 2N (which means p^(a-1) <= N < p^a/2), add now:
        pi_N = 0
        for p in range(2, N + 1):
            if spf[p] == p:
                pi_N += 1
                if p >= 3:
                    q = p
                    while q <= N:
                        x_pp = p * q
                        if x_pp > 2 * N:
                            mult_all[q] += 1
                            ovf_tot += 1
                        q *= p

        missed = sum(1 for v in range(1, N + 1) if mult_all[v] == 0)
        sp_int_col = sum(c - 1 for c in mult_sp.values() if c >= 2)
        # How many of the sp_in semiprimes collide with AT LEAST ONE other x (semiprime or non-semiprime)
        sp_all_col = sum(c for v, c in mult_sp.items() if mult_all[v] >= 2)
        print(f"{N:9d} | {100*missed/N:6.2f}% | {ovf_tot:8d} | {sp_ovf:7d} | {sp_in:7d} | {sp_int_col:10d} | {100*sp_int_col/sp_ovf:9.2f}% | {sp_all_col:10d} | {pi_N:7d}")

    # Breakdown of overflow(N) by omega(x) at N = 10^6
    print("\n=== 2. Overflow(N=10^6) Breakdown by omega(x) & Parity ===")
    N = 1_000_000
    ovf_cat = Counter()
    mult_1e6 = [0] * (N + 1)
    for x in range(2, 2 * N + 1):
        v = x - lam[x]
        if 1 <= v <= N:
            mult_1e6[v] += 1
            if x > N:
                fac = factorize(x, spf)
                w = len(fac)
                is_ev = (fac[0][0] == 2)
                if w == 1:
                    cat = "prime_power_even" if is_ev else "prime_power_odd (<=2N)"
                elif is_ev:
                    cat = f"even omega={w}" if w <= 3 else "even omega>=4"
                else:
                    cat = f"odd omega={w}" if w <= 3 else "odd omega>=4"
                ovf_cat[cat] += 1
    for p in range(3, N + 1):
        if spf[p] == p:
            q = p
            while q <= N:
                if p * q > 2 * N:
                    mult_1e6[q] += 1
                    ovf_cat["prime_power_odd (>2N)"] += 1
                q *= p
    tot_ovf = sum(ovf_cat.values())
    for k, c in ovf_cat.most_common():
        print(f"  {k:25s}: {c:7d} ({100*c/tot_ovf:5.2f}%)")

    # Top collided values v <= 10^6 (excluding v=1)
    top_v = sorted(((mult_1e6[v], v) for v in range(2, N + 1)), reverse=True)[:10]
    print("  Top 10 most-collided values v in [2, 10^6]:", [(v, m) for m, v in top_v])

    # 3. Special shapes survival up to N = 4*10^6
    print("\n=== 3. Special-Shape Survival Rates up to N = 4*10^6 ===")
    # 3a. Balanced odd semiprimes p+2 < q < 1.5*p
    print("  (a) Balanced odd semiprimes p+2 < q < 1.5*p (100% cyclic witness theorem check):")
    primes_sqrt = [p for p in range(5, int((4_000_000) ** 0.5) + 100) if spf[p] == p]
    bal_windows = [(100, 100_000), (100_000, 1_000_000), (1_000_000, 4_000_000)]
    bal_set_1e6 = set()
    for lo, hi in bal_windows:
        tot = 0
        surv = 0
        for i, p in enumerate(primes_sqrt):
            if p * p > hi:
                break
            for j in range(i + 1, len(primes_sqrt)):
                q = primes_sqrt[j]
                if q >= 1.5 * p:
                    break
                if q == p + 2:
                    continue
                n = p * q
                if n > hi:
                    break
                if n >= lo:
                    tot += 1
                    if not hit[n]:
                        surv += 1
                    if hi == 1_000_000:
                        bal_set_1e6.add(n)
        print(f"    [{lo:7d}, {hi:7d}]: {surv:5d}/{tot:5d} ({100*surv/tot:5.2f}%)")

    # Verify 0 non-cyclic witnesses for balanced semiprimes <= 10^6
    non_cyc_bal = 0
    for x in range(2, 2_000_001):
        v = x - lam[x]
        if v in bal_set_1e6:
            if math.gcd(x, lam[x]) != 1:
                non_cyc_bal += 1
    print(f"    Theorem verification (non-cyclic witnesses for balanced pq <= 10^6): {non_cyc_bal} (expected 0)")

    # 3b. Even 2*q (Banks-Luca direct lambda analogue)
    print("  (b) Even 2*q (q odd prime, 2*q <= 4*10^6):")
    for lo, hi in [(100, 1000), (1000, 10000), (10000, 100000), (100000, 500000), (500000, 2000000)]:
        qs = [q for q in range(lo | 1, hi + 1, 2) if spf[q] == q]
        s_all = sum(1 for q in qs if not hit[2 * q])
        q1 = [q for q in qs if q % 4 == 1]
        q3 = [q for q in qs if q % 4 == 3]
        s1 = sum(1 for q in q1 if not hit[2 * q])
        s3 = sum(1 for q in q3 if not hit[2 * q])
        print(f"    q in [{lo:7d},{hi:7d}]: all={100*s_all/len(qs):5.2f}% | q=1(4):{100*s1/len(q1):5.2f}% | q=3(4):{100*s3/len(q3):5.2f}%")

    # 3c. p^2 * q (fixed p = 3, 5)
    print("  (c) 9*q and 25*q (q odd prime != p, <= 4*10^6):")
    for c in (9, 25):
        row = []
        for lo, hi in [(100, 10000), (10000, 50000), (50000, 4_000_000 // c)]:
            qs = [q for q in range(lo | 1, hi + 1, 2) if spf[q] == q and c % q != 0]
            if not qs:
                continue
            s = sum(1 for q in qs if not hit[c * q])
            row.append(f"[{lo},{hi}]:{100*s/len(qs):.2f}%")
        print(f"    {c:2d}*q: " + " | ".join(row))

    # 3d. Coprime to 2*3*5*7*11 (2310)
    print("  (d) Integers n coprime to 2310 (=2*3*5*7*11), non-prime-power:")
    for lo, hi in [(1000, 100000), (100000, 1000000), (1000000, 4000000)]:
        tot = 0
        surv = 0
        for n in range(lo | 1, hi + 1, 2):
            if math.gcd(n, 2310) != 1:
                continue
            if spf[n] == n:
                continue
            tot += 1
            if not hit[n]:
                surv += 1
        print(f"    [{lo:7d},{hi:7d}]: {surv:6d}/{tot:6d} ({100*surv/tot:5.2f}%)")

    # 4. Critical Wall A test: S_cyc(Y) / log(Y) on odd cyclic numbers k <= 500,000
    print("\n=== 4. Wall A Diagnostic: Cyclic-Number Average Sum S_cyc(Y) / log(Y) ===")
    # Compute phi(n) up to 500,000 for A/phi(A)
    Y_max = 500_000
    phi = list(range(Y_max + 1))
    for i in range(2, Y_max + 1):
        if phi[i] == i:
            for j in range(i, Y_max + 1, i):
                phi[j] -= phi[j] // i

    sum_inv_k = 0.0        # sum_{k cyc} 1/k
    sum_sig_over_k = 0.0   # sum_{k cyc} (sigma(lam(k))/lam(k)) / k
    sum_full = 0.0         # sum_{k cyc} (1/k) * sum_{d|lam(k), d even} (1/d) * (A/phi(A)) * (d/phi(d))
    sum_inv_k_all = 0.0    # all odd k (for comparison)
    cyc_cnt = 0

    checkpoints = {1000, 5000, 20000, 100000, 500000}
    print(f"{'Y':>8} | {'cyc/Y':>7} | {'S1/lnY':>8} | {'S_sig/lnY':>10} | {'S_full/lnY':>11} | {'avg sig(lam)/lam':>16}")
    sig_sum_for_avg = 0.0
    for k in range(3, Y_max + 1, 2):
        sum_inv_k_all += 1.0 / k
        lk = lam[k]
        if math.gcd(k, lk) == 1:
            cyc_cnt += 1
            sum_inv_k += 1.0 / k
            # compute sigma(lk)/lk and full d-sum
            # factorize lk to get divisors quickly
            fac_l = factorize(lk, spf)
            divs = [1]
            for pr, ex in fac_l:
                new_divs = []
                pe = 1
                for _ in range(ex + 1):
                    for dv in divs:
                        new_divs.append(dv * pe)
                    pe *= pr
                divs = new_divs
            sig_ratio = 1.0
            for pr, ex in fac_l:
                sig_ratio *= (pr ** (ex + 1) - 1) / ((pr - 1) * (pr ** ex))
            sig_sum_for_avg += sig_ratio
            sum_sig_over_k += sig_ratio / k
            d_term = 0.0
            for d in divs:
                if d & 1:
                    continue
                A = k - lk // d
                # A*d / phi(A*d) <= (A/phi(A)) * (d/phi(d))
                d_term += (1.0 / (A * d)) * (A / phi[A]) * (d / phi[d])
            sum_full += d_term
        if k in checkpoints or k == Y_max - 1:
            Y = k + 1 if k == Y_max - 1 else k
            lnY = math.log(Y)
            print(f"{Y:8d} | {cyc_cnt/(Y/2):7.4f} | {sum_inv_k/lnY:8.4f} | {sum_sig_over_k/lnY:10.4f} | {sum_full/lnY:11.4f} | {sig_sum_for_avg/cyc_cnt:16.4f}")


if __name__ == "__main__":
    test_overflow_and_collisions()
