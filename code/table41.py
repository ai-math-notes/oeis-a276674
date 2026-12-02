#!/usr/bin/env python3
"""Reproduce the Section 4.1 table: #A(N), pi(N), excess'(N), overflow'(N).

Definitions (Proposition 4): for n in [2, N], mult(n) = #{x >= 1 : x - lambda(x) = n};
excess'(N) = sum_{n=2}^{N} max(0, mult(n) - 1); overflow'(N) = #{x > N : 2 <= x - lambda(x) <= N}.
By Theorem 1 every solution with n >= 2 has x <= 2n, except x = p^a (p odd, a >= 2) with n = p^(a-1).
Checks the identity #A(N) = excess'(N) - overflow'(N) + pi(N) for each N.
Pure Python 3, standard library only. Usage: python3 table41.py [N_max]  (default 5000000, about 1-2 minutes)
"""
import sys
from array import array
from math import gcd

NS = [10**3, 10**4, 10**5, 10**6, 4 * 10**6, 5 * 10**6]


def carmichael_table(M):
    """lambda(x) for 0 <= x <= M via a linear smallest-prime-factor sieve."""
    spf = array("i", [0]) * (M + 1)
    primes = []
    for i in range(2, M + 1):
        if spf[i] == 0:
            spf[i] = i
            primes.append(i)
        si = spf[i]
        for p in primes:
            if p > si or p * i > M:
                break
            spf[p * i] = p
    pp = array("q", [0]) * (M + 1)   # prime-power part of x for its smallest prime
    lam = array("q", [0]) * (M + 1)
    lam[1] = 1
    for x in range(2, M + 1):
        p = spf[x]
        m = x // p
        pp[x] = pp[m] * p if m > 1 and spf[m] == p else p
        q = pp[x]
        if p == 2:
            lq = 1 if q == 2 else (2 if q == 4 else q // 4)
        else:
            lq = q // p * (p - 1)
        lr = lam[x // q]
        lam[x] = lr // gcd(lr, lq) * lq
    return spf, lam


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else NS[-1]
    ns = [n for n in NS if n <= nmax] or [nmax]
    N = ns[-1]
    M = 2 * N
    spf, lam = carmichael_table(M)
    # value[x] = x - lambda(x) for x <= 2N; extra = odd prime powers x = p^a > 2N (a >= 2) with p^(a-1) <= N
    extra = []
    for p in range(3, N + 1):
        if spf[p] != p:
            continue
        q = p * p
        while q // p <= N:
            if q > M:
                extra.append((q, q // p))
            q *= p
    print(f"{'N':>9} {'#A(N)':>10} {'pi(N)':>8} {'excess':>10} {'overflow':>10}  identity")
    for n_lim in ns:
        mult = array("i", [0]) * (n_lim + 1)
        overflow = 0
        for x in range(2, 2 * n_lim + 1):
            v = x - lam[x]
            if 2 <= v <= n_lim:
                mult[v] += 1
                if x > n_lim:
                    overflow += 1
        for q, v in extra:
            if v <= n_lim:
                mult[v] += 1
                overflow += 1
        # odd prime powers p^a with 2*n_lim < p^a <= M were already counted above only if <= 2*n_lim; add the rest
        for p in range(3, n_lim + 1):
            if spf[p] != p:
                continue
            q = p * p
            while q // p <= n_lim:
                if 2 * n_lim < q <= M:
                    mult[q // p] += 1
                    overflow += 1
                q *= p
        A = sum(1 for n in range(2, n_lim + 1) if mult[n] == 0)
        exc = sum(m - 1 for m in mult[2:] if m > 1)
        pi = sum(1 for k in range(2, n_lim + 1) if spf[k] == k)
        ok = "OK" if A == exc - overflow + pi else "FAIL"
        print(f"{n_lim:>9} {A:>10} {pi:>8} {exc:>10} {overflow:>10}  {ok}")


if __name__ == "__main__":
    main()
