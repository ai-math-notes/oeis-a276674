#!/usr/bin/env python3
"""
Round 3 analysis for OEIS A276674:
1. Complete witness-shape breakdown for odd semiprimes n = p*q <= 10^6 (p < q odd primes).
2. Banks-Luca style x = P*k (P = P^+(x)) decomposition & size-of-k / omega(x) distribution.
3. Fixed small odd primes p in {3, 5, 7, 11}: witness breakdown at N=10^6 and
   survival-rate trends up to N=5*10^6 (by q-window and q mod 4, mod 12, mod 24).
4. Concrete breaking examples (RULES 8-4) for fixed-p (e.g. 5*q with q = 1 mod 4).
"""

import math
import time
from collections import Counter, defaultdict
from sieve import build_sieve, factorize, fmt_factor


def classify_x(x: int, spf: list[int]):
    """Return (fine_shape, coarse_shape, omega, is_sqfree, P_max, k_rest, p2_div)."""
    fac = factorize(x, spf)
    omega = len(fac)
    is_sqfree = all(e == 1 for _, e in fac)
    P_max, e_max = fac[-1]
    p2_div = (e_max >= 2)
    k_rest = x // P_max if not p2_div else x // (P_max ** e_max)

    if fac[0][0] == 2:
        return "even", "even", omega, is_sqfree, P_max, k_rest, p2_div
    if omega == 1:
        return "odd_prime_power", "odd_prime_power", omega, is_sqfree, P_max, k_rest, p2_div

    if omega == 2:
        (p1, e1), (p2, e2) = fac
        if e1 == 1 and e2 == 1:
            if p1 == 3:
                fine = "3*r"
            elif p1 == 5:
                fine = "5*r"
            elif p1 == 7:
                fine = "7*r"
            elif p1 <= 19:
                fine = "s*r (11<=s<=19)"
            else:
                fine = "s*r (s>=23)"
            coarse = "omega=2 sqfree (s*r)"
        else:
            if p1 == 3 and e2 == 1:
                fine = "3^a*r (a>=2)"
            elif e2 == 1:
                fine = "s^a*r (s>=5,a>=2)"
            else:
                fine = "s^a*r^b (b>=2)"
            coarse = "omega=2 non-sqfree"
    elif omega == 3:
        if is_sqfree:
            if fac[0][0] == 3 and fac[1][0] == 5:
                fine = "3*5*r"
            elif fac[0][0] == 3:
                fine = "3*s*r (s>=7)"
            else:
                fine = "r1*r2*r3 (r1>=5)"
            coarse = "omega=3 sqfree"
        else:
            fine = "omega=3 non-sqfree"
            coarse = "omega=3 non-sqfree"
    else:
        fine = "omega>=4 sqfree" if is_sqfree else "omega>=4 non-sqfree"
        coarse = "omega>=4"

    return fine, coarse, omega, is_sqfree, P_max, k_rest, p2_div


def analyze_1e6():
    N = 1_000_000
    M = 2 * N
    t0 = time.time()
    terms, hit, spf, lam, first_witness, elapsed = build_sieve(N)
    print(f"[N=10^6] build_sieve completed in {elapsed:.2f}s")

    # Identify all odd semiprimes n = p*q <= N (3 <= p < q)
    is_pq = bytearray(N + 1)
    pq_list = []
    for n in range(15, N + 1, 2):
        p = spf[n]
        if p == n:
            continue
        q = n // p
        if q > p and spf[q] == q:
            is_pq[n] = 1
            pq_list.append(n)

    tot_pq = len(pq_list)
    surv_pq = sum(1 for n in pq_list if not hit[n])
    elim_pq = tot_pq - surv_pq
    print(f"Odd semiprimes p*q <= 10^6 (p<q): total={tot_pq}, surviving={surv_pq} ({100*surv_pq/tot_pq:.2f}%), eliminated={elim_pq} ({100*elim_pq/tot_pq:.2f}%)")

    # Collect ALL witnesses x <= 2N for every odd semiprime n = p*q <= N
    fine_pairs = Counter()
    coarse_pairs = Counter()
    fine_hits = defaultdict(set)
    coarse_hits = defaultdict(set)
    n_witness_fine = defaultdict(set)
    n_witness_coarse = defaultdict(set)
    n_witness_count = Counter()

    # Track Banks-Luca x = P*k decomposition
    p2_div_hits = set()
    sqfree_P_hits = set()
    k_buckets = defaultdict(set)
    k_prime_hits = set()
    k_comp_hits = set()
    d_eq_lam_hits = set()  # d = lambda(k) -> B = 1, A = k - 1
    d_lt_lam_hits = set()  # d < lambda(k) -> B > 1
    P_gt_sqrt_hits = set() # P > sqrt(x), i.e. k < P
    P_lt_sqrt_hits = set() # P < sqrt(x), i.e. k > P (smooth x!)

    # Also track fixed p in {3, 5, 7, 11}
    fixed_ps = (3, 5, 7, 11)
    fp_fine_hits = {p: defaultdict(set) for p in fixed_ps}
    fp_coarse_hits = {p: defaultdict(set) for p in fixed_ps}
    fp_n_coarse = {p: defaultdict(set) for p in fixed_ps}
    fp_witnesses = {p: defaultdict(list) for p in fixed_ps}

    for x in range(2, M + 1):
        v = x - lam[x]
        if 15 <= v <= N and is_pq[v]:
            fine, coarse, omega, is_sqfree, P_max, k_rest, p2_div = classify_x(x, spf)
            fine_pairs[fine] += 1
            coarse_pairs[coarse] += 1
            fine_hits[fine].add(v)
            coarse_hits[coarse].add(v)
            n_witness_fine[v].add(fine)
            n_witness_coarse[v].add(coarse)
            n_witness_count[v] += 1

            if p2_div:
                p2_div_hits.add(v)
            else:
                sqfree_P_hits.add(v)
                lk = lam[k_rest]
                d = math.gcd(P_max - 1, lk)
                if d == lk:
                    d_eq_lam_hits.add(v)
                else:
                    d_lt_lam_hits.add(v)
                if spf[k_rest] == k_rest:
                    k_prime_hits.add(v)
                else:
                    k_comp_hits.add(v)
                if k_rest < P_max:
                    P_gt_sqrt_hits.add(v)
                else:
                    P_lt_sqrt_hits.add(v)
                if k_rest <= 10:
                    kb = "k<=10"
                elif k_rest <= 100:
                    kb = "11<=k<=100"
                elif k_rest <= 1000:
                    kb = "101<=k<=1000"
                elif k_rest <= 10000:
                    kb = "1001<=k<=10000"
                else:
                    kb = "k>10000"
                k_buckets[kb].add(v)

            p_v = spf[v]
            if p_v in fixed_ps:
                fp_fine_hits[p_v][fine].add(v)
                fp_coarse_hits[p_v][coarse].add(v)
                fp_n_coarse[p_v][v].add(coarse)
                if len(fp_witnesses[p_v][v]) < 8:
                    fp_witnesses[p_v][v].append(x)

    # Check impossible shapes
    print(f"Verification: even hits = {fine_pairs['even']}, odd_prime_power hits = {fine_pairs['odd_prime_power']}")
    avg_w = sum(n_witness_count.values()) / elim_pq
    only_1 = sum(1 for v, c in n_witness_count.items() if c == 1)
    print(f"Total witness pairs (x, pq): {sum(n_witness_count.values())} (avg {avg_w:.2f} per eliminated pq; uniquely witnessed: {only_1}/{elim_pq} = {100*only_1/elim_pq:.1f}%)")

    # Fine breakdown
    print("\n=== 1. Fine Witness Shape Breakdown for n = p*q <= 10^6 ===")
    fine_order = [
        "3*r", "5*r", "7*r", "s*r (11<=s<=19)", "s*r (s>=23)",
        "3^a*r (a>=2)", "s^a*r (s>=5,a>=2)", "s^a*r^b (b>=2)",
        "3*5*r", "3*s*r (s>=7)", "r1*r2*r3 (r1>=5)",
        "omega=3 non-sqfree", "omega>=4 sqfree", "omega>=4 non-sqfree"
    ]
    print(f"{'Shape':22s} | {'Pairs':>8} | {'Distinct pq':>11} | {'% of all pq':>11} | {'% of elim':>9} | {'Exclusive':>9}")
    for sh in fine_order:
        prs = fine_pairs[sh]
        dist = len(fine_hits[sh])
        excl = sum(1 for v in fine_hits[sh] if len(n_witness_fine[v]) == 1)
        print(f"{sh:22s} | {prs:8d} | {dist:11d} | {100*dist/tot_pq:10.2f}% | {100*dist/elim_pq:8.2f}% | {excl:9d}")

    # Coarse breakdown
    print("\n=== 2. Coarse Witness Shape Breakdown for n = p*q <= 10^6 ===")
    coarse_order = [
        "omega=2 sqfree (s*r)", "omega=2 non-sqfree",
        "omega=3 sqfree", "omega=3 non-sqfree", "omega>=4"
    ]
    print(f"{'Coarse Shape':22s} | {'Pairs':>8} | {'Distinct pq':>11} | {'% of all pq':>11} | {'% of elim':>9} | {'Exclusive':>9}")
    for sh in coarse_order:
        prs = coarse_pairs[sh]
        dist = len(coarse_hits[sh])
        excl = sum(1 for v in coarse_hits[sh] if len(n_witness_coarse[v]) == 1)
        print(f"{sh:22s} | {prs:8d} | {dist:11d} | {100*dist/tot_pq:10.2f}% | {100*dist/elim_pq:8.2f}% | {excl:9d}")

    # omega=2 vs omega>=3 Venn diagram
    w2_set = coarse_hits["omega=2 sqfree (s*r)"] | coarse_hits["omega=2 non-sqfree"]
    w3_set = coarse_hits["omega=3 sqfree"] | coarse_hits["omega=3 non-sqfree"] | coarse_hits["omega>=4"]
    print(f"\nVenn (omega=2 vs omega>=3) among eliminated {elim_pq} odd semiprimes:")
    print(f"  Hit by omega=2 total:     {len(w2_set):6d} ({100*len(w2_set)/tot_pq:.2f}% of all pq, {100*len(w2_set)/elim_pq:.2f}% of elim)")
    print(f"  Hit by omega>=3 total:    {len(w3_set):6d} ({100*len(w3_set)/tot_pq:.2f}% of all pq, {100*len(w3_set)/elim_pq:.2f}% of elim)")
    print(f"  ONLY omega=2:             {len(w2_set - w3_set):6d} ({100*len(w2_set - w3_set)/elim_pq:.2f}% of elim)")
    print(f"  ONLY omega>=3:            {len(w3_set - w2_set):6d} ({100*len(w3_set - w2_set)/elim_pq:.2f}% of elim)")
    print(f"  BOTH omega=2 & omega>=3:  {len(w2_set & w3_set):6d} ({100*len(w2_set & w3_set)/elim_pq:.2f}% of elim)")

    # Banks-Luca x = P*k breakdown
    print("\n=== 3. Banks-Luca x = P*k Decomposition (P = P^+(x)) ===")
    print(f"  P^2 | x (non-sqfree at P): {len(p2_div_hits):6d} ({100*len(p2_div_hits)/tot_pq:.2f}% of all pq; exclusive: {len(p2_div_hits - sqfree_P_hits)})")
    print(f"  P || x, k < P (P > sqrt):  {len(P_gt_sqrt_hits):6d} ({100*len(P_gt_sqrt_hits)/tot_pq:.2f}% of all pq)")
    print(f"  P || x, k > P (smooth x):  {len(P_lt_sqrt_hits):6d} ({100*len(P_lt_sqrt_hits)/tot_pq:.2f}% of all pq; exclusive of P>sqrt: {len(P_lt_sqrt_hits - P_gt_sqrt_hits)})")
    print(f"  P || x, k prime:           {len(k_prime_hits):6d} ({100*len(k_prime_hits)/tot_pq:.2f}% of all pq)")
    print(f"  P || x, k composite:       {len(k_comp_hits):6d} ({100*len(k_comp_hits)/tot_pq:.2f}% of all pq; exclusive of k prime: {len(k_comp_hits - k_prime_hits)})")
    print(f"  P || x, d = lambda(k):     {len(d_eq_lam_hits):6d} ({100*len(d_eq_lam_hits)/tot_pq:.2f}% of all pq)")
    print(f"  P || x, d < lambda(k):     {len(d_lt_lam_hits):6d} ({100*len(d_lt_lam_hits)/tot_pq:.2f}% of all pq; exclusive of d=lam: {len(d_lt_lam_hits - d_eq_lam_hits)})")
    print("  By k bucket (for P || x):")
    for kb in ["k<=10", "11<=k<=100", "101<=k<=1000", "1001<=k<=10000", "k>10000"]:
        s = k_buckets[kb]
        print(f"    {kb:15s}: {len(s):6d} ({100*len(s)/tot_pq:.2f}% of all pq)")

    # Fixed p in {3, 5, 7, 11} witness breakdown at N = 10^6
    print("\n=== 4. Fixed p in {3, 5, 7, 11}: Witness Breakdown (p*q <= 10^6, q > p) ===")
    for p in fixed_ps:
        qs = [n // p for n in pq_list if spf[n] == p]
        tot = len(qs)
        surv = sum(1 for q in qs if not hit[p * q])
        elim = tot - surv
        w2 = fp_coarse_hits[p]["omega=2 sqfree (s*r)"] | fp_coarse_hits[p]["omega=2 non-sqfree"]
        w3 = fp_coarse_hits[p]["omega=3 sqfree"] | fp_coarse_hits[p]["omega=3 non-sqfree"] | fp_coarse_hits[p]["omega>=4"]
        print(f"\n  --- p = {p}: total={tot}, surviving={surv} ({100*surv/tot:.2f}%), eliminated={elim} ({100*elim/tot:.2f}%) ---")
        print(f"      omega=2: {len(w2)} ({100*len(w2)/tot:.2f}%), omega>=3: {len(w3)} ({100*len(w3)/tot:.2f}%), ONLY omega>=3: {len(w3 - w2)} ({100*len(w3 - w2)/tot:.2f}%)")
        top_fines = sorted(fp_fine_hits[p].items(), key=lambda kv: -len(kv[1]))[:8]
        line = ", ".join(f"{k}:{len(v)}({100*len(v)/tot:.1f}%)" for k, v in top_fines)
        print(f"      Top shapes: {line}")

        # Split by q mod 4
        for r4 in (1, 3):
            sub_qs = [q for q in qs if q % 4 == r4]
            sub_ns = {p * q for q in sub_qs}
            sub_surv = sum(1 for q in sub_qs if not hit[p * q])
            sub_w2 = len(w2 & sub_ns)
            sub_w3 = len(w3 & sub_ns)
            sub_only3 = len((w3 - w2) & sub_ns)
            sub_3r = len(fp_fine_hits[p]["3*r"] & sub_ns)
            sub_5r = len(fp_fine_hits[p]["5*r"] & sub_ns)
            print(f"      q={r4}(4): surv={sub_surv}/{len(sub_qs)} ({100*sub_surv/len(sub_qs):.2f}%) | 3*r:{100*sub_3r/len(sub_qs):.1f}%, 5*r:{100*sub_5r/len(sub_qs):.1f}%, w=2:{100*sub_w2/len(sub_qs):.1f}%, w>=3:{100*sub_w3/len(sub_qs):.1f}%, ONLY w>=3:{100*sub_only3/len(sub_qs):.1f}%")

    # Concrete breaking examples for RULES 8-4:
    # 5*q with q = 1 mod 4 (highest survival ~48.4%), and 5*q with q = 17 mod 24,
    # showing explicit large eliminated examples with ONLY omega>=3 or composite k witnesses!
    print("\n=== 5. Concrete Breaking Examples (RULES 8-4) ===")
    p = 5
    # Find large q = 1 mod 4 (and q = 17 mod 24) where 5*q is eliminated ONLY by omega>=3
    ex_only3 = []
    ex_big_sr = []
    for n in reversed(pq_list):
        if spf[n] != 5:
            continue
        q = n // 5
        if q % 4 != 1 or not hit[n]:
            continue
        cs = fp_n_coarse[5][n]
        if ("omega=2 sqfree (s*r)" not in cs) and ("omega=2 non-sqfree" not in cs):
            if len(ex_only3) < 5:
                ex_only3.append((q, n, fp_witnesses[5][n]))
        elif ("3*r" not in n_witness_fine[n]) and ("5*r" not in n_witness_fine[n]) and ("7*r" not in n_witness_fine[n]):
            if len(ex_big_sr) < 5:
                ex_big_sr.append((q, n, fp_witnesses[5][n]))
        if len(ex_only3) >= 5 and len(ex_big_sr) >= 5:
            break

    print("  5*q (q=1 mod 4) eliminated ONLY by omega>=3:")
    for q, n, ws in ex_only3:
        wstr = "; ".join(f"{x}={fmt_factor(x, spf)} (lam={lam[x]})" for x in ws[:3])
        print(f"    q={q} (q%24={q%24}), n=5*{q}={n}: {wstr}")
    print("  5*q (q=1 mod 4) eliminated by larger s*r (no 3r/5r/7r):")
    for q, n, ws in ex_big_sr:
        wstr = "; ".join(f"{x}={fmt_factor(x, spf)} (lam={lam[x]})" for x in ws[:3])
        print(f"    q={q} (q%24={q%24}), n=5*{q}={n}: {wstr}")

    # Also check naive sieve sum for fixed p=5, q = 1 mod 4:
    # For each odd k <= 500, d | lam(k), A = k - lam(k)/d, B = lam(k)/d,
    # check whether 5*q = A*P + B is congruentially admissible for q=1(4)
    print("\n=== 6. Naive Sieve Sum Check (fixed p=5, q=1 mod 4, x = P*k, k <= 200) ===")
    admissible_pairs = 0
    sum_inv_A = 0.0
    for k in range(3, 201, 2):
        lk = lam[k]
        # divisors of lk
        divs = [d for d in range(1, lk + 1) if lk % d == 0]
        for d in divs:
            B = lk // d
            A = k - B
            # Need 5*q = A*P + B with q=1(4) => 5*q = 1 (mod 4)
            # Also P odd prime => P = 1 or 3 mod 4, and d = gcd(P-1, lk) => d | P-1
            # Check mod gcd(A, 4) and mod 5:
            # 5 | A*P + B => if 5 | A and 5 ∤ B, impossible
            if A % 5 == 0 and B % 5 != 0:
                continue
            # Check if there exists odd P > 5 with d | P-1 and A*P + B = 1 (mod 4)
            ok4 = False
            for P4 in (1, 3):
                if (A * P4 + B) % 4 == 1:
                    if d % 4 == 0 and P4 != 1:
                        continue
                    ok4 = True
            if not ok4:
                continue
            admissible_pairs += 1
            sum_inv_A += 1.0 / A
    print(f"  Admissible (k, d) pairs with odd k <= 200 for 5*q (q=1 mod 4): {admissible_pairs}, sum(1/A) = {sum_inv_A:.3f}")


def analyze_fixed_p_5e6():
    N = 5_000_000
    t0 = time.time()
    _, hit, spf, _, _, elapsed = build_sieve(N)
    print(f"\n[N=5*10^6] build_sieve completed in {elapsed:.2f}s")

    odd_primes = [q for q in range(3, N // 3 + 1, 2) if spf[q] == q]

    print("=== 7. Fixed p in {3, 5, 7, 11}: Survival Rate Trend up to p*q <= 5*10^6 ===")
    windows = [
        (100, 1_000),
        (1_000, 10_000),
        (10_000, 100_000),
        (100_000, 300_000),
        (300_000, 700_000),
        (700_000, 1_666_666),
    ]
    for p in (3, 5, 7, 11):
        print(f"\n  p = {p} (max q = {N // p}):")
        print(f"    {'q-window':20s} | {'All q':>14} | {'q=1(4)':>14} | {'q=3(4)':>14}")
        for lo, hi in windows:
            hi_eff = min(hi, N // p)
            if lo >= hi_eff:
                continue
            qs = [q for q in odd_primes if lo <= q <= hi_eff and q > p]
            if not qs:
                continue
            s_all = sum(1 for q in qs if not hit[p * q])
            q1 = [q for q in qs if q % 4 == 1]
            q3 = [q for q in qs if q % 4 == 3]
            s1 = sum(1 for q in q1 if not hit[p * q])
            s3 = sum(1 for q in q3 if not hit[p * q])
            print(f"    [{lo:7d},{hi_eff:7d}] | {100*s_all/len(qs):5.2f}% ({s_all:5d}) | {100*s1/len(q1):5.2f}% ({s1:5d}) | {100*s3/len(q3):5.2f}% ({s3:5d})")

        # Best mod 24 residue class for this p across [10^4, N/p]
        qs_big = [q for q in odd_primes if 10_000 <= q <= N // p and q > p]
        mod24 = []
        for r24 in (1, 5, 7, 11, 13, 17, 19, 23):
            sub = [q for q in qs_big if q % 24 == r24]
            surv = sum(1 for q in sub if not hit[p * q])
            mod24.append((100 * surv / len(sub), r24, surv, len(sub)))
        mod24.sort(reverse=True)
        top3 = ", ".join(f"q={r}(24):{pct:.2f}%" for pct, r, _, _ in mod24[:3])
        bot2 = ", ".join(f"q={r}(24):{pct:.2f}%" for pct, r, _, _ in mod24[-2:])
        print(f"    Best mod 24 (q>=10^4): {top3}  |  Worst: {bot2}")


if __name__ == "__main__":
    analyze_1e6()
    analyze_fixed_p_5e6()
