#!/usr/bin/env python3
"""Breakdown of overflow'(N) = #{x > N : 2 <= x - lambda(x) <= N} by the shape of x (Section 5.2, N = 10^6).
Pure Python 3, standard library only (uses table41.py). About 10 seconds."""
from math import gcd
from table41 import carmichael_table

N = 10**6
M = 2 * N
spf, lam = carmichael_table(M)


def factor(x):
    f = {}
    while x > 1:
        p = spf[x]
        f[p] = f.get(p, 0) + 1
        x //= p
    return f


cnt = {}
total = 0
for x in range(N + 1, M + 1):          # Theorem 1: non-prime-power solutions have x <= 2N
    v = x - lam[x]
    if 2 <= v <= N:
        f = factor(x)
        total += 1
        if len(f) == 1:
            k = "power of 2" if 2 in f else "odd prime power p^a (a >= 2)"
        elif len(f) == 2 and 2 not in f and all(a == 1 for a in f.values()):
            p, q = f
            k = "odd semiprime, gcd(p-1,q-1)=2" if gcd(p - 1, q - 1) == 2 else "odd semiprime, gcd(p-1,q-1)>2"
        elif len(f) == 2:
            k = "other omega(x)=2"
        else:
            k = "omega(x)>=3"
        cnt[k] = cnt.get(k, 0) + 1
extra = 0                               # odd prime powers p^a > 2N with p^(a-1) <= N
for p in range(3, N + 1):
    if spf[p] != p:
        continue
    q = p * p
    while q // p <= N:
        if q > M:
            extra += 1
        q *= p
k = "odd prime power p^a (a >= 2)"
cnt[k] = cnt.get(k, 0) + extra
total += extra
print(f"overflow'({N}) = {total}")
for k, v in sorted(cnt.items(), key=lambda t: -t[1]):
    print(f"  {k:36s} {v:8d}  {100 * v / total:5.1f}%")
