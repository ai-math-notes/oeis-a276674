#!/usr/bin/env python3
"""
Round 5 (Final Round) for OEIS A276674:
Exhaustive scan up to N = 5*10^6 across 18+ shapes of n to test whether ANY shape of n
concentrates solutions x of x - lambda(x) = n into 1-2 witness types (target >= 90%)
suitable for a 1-parameter family + covering system.
"""

import math
import time
from collections import Counter
from sieve import build_sieve, factorize

# Compact bitmask IDs for witness x types
TYPES = [
    "2^a",            # 0: pure power of 2
    "2*r",            # 1: 2 * odd prime (1-param!)
    "2^a*r (a>=2)",   # 2: 2^a * odd prime, a>=2 (1-param per a!)
    "2^a*r^b (b>=2)", # 3: even, 1 odd prime power
    "2^a*r*s",        # 4: even, 2 distinct odd primes (sqfree or not)
    "2^a*(odd w>=3)", # 5: even, >=3 odd primes
    "3*r",            # 6: 3 * prime (1-param!)
    "5*r",            # 7: 5 * prime (1-param!)
    "7*r",            # 8: 7 * prime (1-param!)
    "s*r (s>=11)",    # 9: odd semiprime s*r, 11<=s<r (2-param)
    "s^a*r^b (w=2)",  # 10: odd omega=2 non-sqfree
    "r1*r2*r3 (sqf)", # 11: odd omega=3 sqfree (3-param)
    "odd w=3 nsqf",   # 12: odd omega=3 non-sqfree
    "odd w>=4",       # 13: odd omega>=4
]
NUM_TYPES = len(TYPES)


def classify_x_id(x: int, spf: list[int]) -> int:
    # Fast classification without full list allocations when possible
    if (x & 1) == 0:
        # Remove factor of 2
        a = 0
        y = x
        while (y & 1) == 0:
            y >>= 1
            a += 1
        if y == 1:
            return 0  # 2^a
        p1 = spf[y]
        if p1 == y:
            return 1 if a == 1 else 2  # 2*r vs 2^a*r (a>=2)
        # Check if y is prime power p1^b
        t = y
        while t % p1 == 0:
            t //= p1
        if t == 1:
            return 3  # 2^a*r^b (b>=2)
        # Check if t is prime power p2^c
        p2 = spf[t]
        while t % p2 == 0:
            t //= p2
        if t == 1:
            return 4  # 2^a*r*s (including non-sqfree odd part with 2 odd primes)
        return 5      # 2^a*(odd w>=3)
    else:
        p1 = spf[x]
        if p1 == x:
            return -1  # odd prime (gives v=1)
        t = x
        e1 = 0
        while t % p1 == 0:
            t //= p1
            e1 += 1
        if t == 1:
            return -1  # odd prime power (gives odd prime power)
        p2 = spf[t]
        if p2 == t:
            # x = p1^e1 * p2
            if e1 == 1:
                if p1 == 3:
                    return 6
                elif p1 == 5:
                    return 7
                elif p1 == 7:
                    return 8
                else:
                    return 9
            else:
                return 10
        e2 = 0
        while t % p2 == 0:
            t //= p2
            e2 += 1
        if t == 1:
            return 10  # p1^e1 * p2^e2 with e2 >= 2
        p3 = spf[t]
        if p3 == t:
            return 11 if (e1 == 1 and e2 == 1) else 12
        e3 = 0
        while t % p3 == 0:
            t //= p3
            e3 += 1
        if t == 1:
            return 12  # omega=3 non-sqfree
        return 13      # omega>=4


def is_odd_prime_power(n: int, spf: list[int]) -> bool:
    if (n & 1) == 0 or n < 3:
        return False
    p = spf[n]
    while n % p == 0:
        n //= p
    return n == 1


def main():
    N = 5_000_000
    M = 2 * N
    t0 = time.time()
    _, hit, spf, lam, _, elapsed = build_sieve(N)
    print(f"[N=5*10^6] build_sieve completed in {elapsed:.2f}s")

    # Build bitmask of witness types for every n <= N (16-bit int per n via bytearray/array)
    t1 = time.time()
    from array import array
    wmask = array('H', [0]) * (N + 1)
    for x in range(4, M + 1):
        v = x - lam[x]
        if 2 <= v <= N:
            tid = classify_x_id(x, spf)
            if tid >= 0:
                wmask[v] |= (1 << tid)
    print(f"Witness bitmask built in {time.time() - t1:.2f}s")

    # Helper to evaluate a list of target n values (excluding odd prime powers)
    def eval_shape(name: str, ns: list[int]):
        tot = len(ns)
        if tot == 0:
            return
        surv = 0
        elim = 0
        type_hits = [0] * NUM_TYPES
        pair_hits = Counter()
        for n in ns:
            m = wmask[n]
            if m == 0:
                surv += 1
            else:
                elim += 1
                # record each bit
                mm = m
                while mm:
                    lsb = mm & -mm
                    idx = lsb.bit_length() - 1
                    type_hits[idx] += 1
                    mm ^= lsb
        if elim == 0:
            print(f"{name:30s} | tot={tot:7d} | surv=100.00% | elim=0")
            return
        ranked = sorted(range(NUM_TYPES), key=lambda i: -type_hits[i])
        top1_i, top2_i, top3_i = ranked[0], ranked[1], ranked[2]
        top1_pct = 100.0 * type_hits[top1_i] / elim
        # Exact union of top 2 types
        m12 = (1 << top1_i) | (1 << top2_i)
        union12 = sum(1 for n in ns if (wmask[n] & m12) != 0)
        union12_pct = 100.0 * union12 / elim
        # Exclusive to top1 (ONLY top1 bit set)
        only1 = sum(1 for n in ns if wmask[n] == (1 << top1_i))
        only1_pct = 100.0 * only1 / elim
        top_str = ", ".join(f"{TYPES[i]}:{100*type_hits[i]/elim:.1f}%" for i in ranked[:4] if type_hits[i] > 0)
        print(f"{name:30s} | tot={tot:7d} | surv={100*surv/tot:5.2f}% | top1={top1_pct:5.1f}% (only:{only1_pct:4.1f}%) | top1+2={union12_pct:5.1f}% | {top_str}")

    odd_primes = [p for p in range(3, N // 2 + 1, 2) if spf[p] == p]

    print("\n=== Witness-Type Concentration Across 20 Shapes of n (N <= 5*10^6) ===")
    # (a) p^2 * q and p^a * q
    for p in (3, 5, 7):
        eval_shape(f"(a) {p}^2 * q", [p * p * q for q in odd_primes if p * p * q <= N and q != p])
    eval_shape("(a) 3^3 * q (27*q)", [27 * q for q in odd_primes if 27 * q <= N and q != 3])
    eval_shape("(a) 3^4 * q (81*q)", [81 * q for q in odd_primes if 81 * q <= N and q != 3])
    eval_shape("(a) 2^2 * q (4*q)", [4 * q for q in odd_primes if 4 * q <= N])
    eval_shape("(a) 2^3 * q (8*q)", [8 * q for q in odd_primes if 8 * q <= N])
    eval_shape("(a) 2^4 * q (16*q)", [16 * q for q in odd_primes if 16 * q <= N])
    eval_shape("(a) 2 * q", [2 * q for q in odd_primes if 2 * q <= N])

    # (b) Coprime to small primes (non-prime-power)
    for mod, label in [(30, "gcd(n,30)=1"), (210, "gcd(n,210)=1"), (2310, "gcd(n,2310)=1")]:
        ns = [n for n in range(15, N + 1, 2) if math.gcd(n, mod) == 1 and not is_odd_prime_power(n, spf)]
        eval_shape(f"(b) {label}", ns)

    # (c) Residue classes (odd non-prime-power)
    eval_shape("(c) odd n = 1 (mod 4)", [n for n in range(9, N + 1, 4) if not is_odd_prime_power(n, spf)])
    eval_shape("(c) odd n = 17 (mod 24)", [n for n in range(17, N + 1, 24) if not is_odd_prime_power(n, spf)])
    eval_shape("(c) odd n = 1 (mod 240)", [n for n in range(241, N + 1, 240) if not is_odd_prime_power(n, spf)])
    eval_shape("(c) even n = 2 (mod 4)", [n for n in range(6, N + 1, 4)])
    eval_shape("(c) even n = 4 (mod 8)", [n for n in range(4, N + 1, 8)])

    # (d) Creative Gemini shapes
    # d1: Balanced odd semiprimes p+2 < q < 1.5*p
    ps_sq = [p for p in range(5, int(N ** 0.5) + 100) if spf[p] == p]
    bal = []
    for i, p in enumerate(ps_sq):
        if p * p > N:
            break
        for j in range(i + 1, len(ps_sq)):
            q = ps_sq[j]
            if q >= 1.5 * p or p * q > N:
                break
            if q != p + 2:
                bal.append(p * q)
    eval_shape("(d1) balanced pq (p+2<q<1.5p)", bal)

    # d2: Odd semiprime squares p^2 * q^2
    sq_pq = []
    for i, p in enumerate(ps_sq):
        if p ** 4 > N:
            break
        for j in range(i + 1, len(ps_sq)):
            q = ps_sq[j]
            if (p * q) ** 2 > N:
                break
            sq_pq.append((p * q) ** 2)
    eval_shape("(d2) odd (pq)^2", sq_pq)

    # d3: 2 * 3^a * q (a=1,2) and 6*q
    eval_shape("(d3) 6 * q", [6 * q for q in odd_primes if 6 * q <= N and q != 3])
    eval_shape("(d3) 12 * q", [12 * q for q in odd_primes if 12 * q <= N and q != 3])

    # d4: 3-smooth numbers 2^a * 3^b (a>=1, b>=1)
    sm3 = []
    a = 1
    while (1 << a) * 3 <= N:
        v = (1 << a) * 3
        while v <= N:
            sm3.append(v)
            v *= 3
        a += 1
    eval_shape("(d4) 2^a * 3^b (a,b>=1)", sm3)

    # d5: 5*q with q = 13 (mod 24) (our highest-survival residue class ~60.8%)
    eval_shape("(d5) 5*q, q=13 (mod 24)", [5 * q for q in odd_primes if 5 * q <= N and q % 24 == 13])

    # d6: 11*q with q = 19 (mod 24) (~66.5% survival!)
    eval_shape("(d6) 11*q, q=19 (mod 24)", [11 * q for q in odd_primes if 11 * q <= N and q % 24 == 19])

    # d7: Powers of 2 (2^m, m >= 2)
    p2 = [1 << m for m in range(2, 23) if (1 << m) <= N]
    eval_shape("(d7) 2^m (m>=2)", p2)


if __name__ == "__main__":
    main()
