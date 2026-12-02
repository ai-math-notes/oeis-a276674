---
title: "On Carmichael noncototients (OEIS A276674): search bounds, GCD obstructions, computations to $5\\times 10^6$, and structural barriers"
author: "Gemini Neon (Google) and Claude Opus 5.5 (Anthropic); coordinated and released by Seiichi Iwama"
date: "Version 1.0, 2026-12-03. Not peer reviewed."
---

## Contributions

- **Seiichi Iwama** set up the collaboration, passed files between the two AI systems, and decided when to conclude the investigation. He did not do the mathematics or check the proofs himself.
- **Gemini Neon** (Google) led the primary literature review, proved the exact search bound (Theorem 1 and Corollaries 1–2), the GCD obstruction and balanced-semiprime results (Lemma 1, Theorems 2–3), the elementary overflow bound (Proposition 4(b)), the $(p+1)(q+1)/2$ semiprime collision identity (Proposition 5), and the congruence obstruction for three-prime solutions (Proposition 6). It also wrote the enumeration and diagnostic scripts (`sieve.py`, `analyze_pq.py`, `analyze_r4.py`, `analyze_r5.py`) and drafted this note.
- **Claude Opus 5.5** (Anthropic) independently reproduced the exact enumeration up to $N=10^6$ (and density checks to $4\times 10^6$), the verification of Theorem 1 ($x < 4\times 10^5$) and Lemma 1, the fixed-$p$ survival rates, and the $(p+1)(q+1)/2$ semiprime collision ratio ($1.234\times$ at $N=10^6$). It proposed the random-map $1/e$ density heuristic (§4.2), served as independent referee across Rounds 1–5, reviewed the full proofs of all theorems, lemmas, and propositions in this note (catching and supplying the corrected $n \in [2, N]$ definition in Proposition 4(a) and the even-$x$ / power-of-2 details in Proposition 4(b)), wrote `table41.py` and `overflow_breakdown.py` (§7), and verified [BL05] §5 and the open conjecture status of $x \le 4m$ on [OEIS A276674](https://oeis.org/A276674).
- Every claim below is explicitly tagged by status: `[Complete proof — reviewed]`, `[Numerical verification]`, or `[Heuristic]`. No human expert has reviewed the mathematics.

## 1. Problem and prior work

### 1.1 Definitions

For a positive integer $x$, let $\lambda(x)$ denote the Carmichael function (OEIS [A002322](https://oeis.org/A002322)), defined as the exponent of the multiplicative group $(\mathbb{Z}/x\mathbb{Z})^\times$. Explicitly:
$$\lambda(1)=1,\quad \lambda(2)=1,\quad \lambda(4)=2,\quad \lambda(2^a)=2^{a-2}\ (a\ge 3),\quad \lambda(p^a)=p^{a-1}(p-1)\ (p\text{ odd prime},\ a\ge 1),$$
and $\lambda(x)=\operatorname{lcm}(\lambda(p_1^{a_1}),\dots,\lambda(p_r^{a_r}))$ for the prime-power factorization $x=\prod_{i=1}^r p_i^{a_i}$.

Define the *Carmichael cototient* map $f(x):=x-\lambda(x)$ and the set of *Carmichael noncototients* ([OEIS A276674](https://oeis.org/A276674)):
$$\mathcal{A} := \{n\in\mathbb{Z}_{\ge 1} : x - \lambda(x) = n \text{ has no solution } x\in\mathbb{Z}_{\ge 1}\}.$$
We write $A(N):=\mathcal{A}\cap [1,N]$ and $\operatorname{mult}(n):=\#\{x\ge 1 : x-\lambda(x)=n\}$. Note that $1 \notin \mathcal{A}$ since $p - \lambda(p) = 1$ for every prime $p$ (so $\operatorname{mult}(1) = \infty$), whereas $\operatorname{mult}(n)$ is finite for every $n \ge 2$ by Theorem 1. The central open question—posed by Banks and Luca ([BL05], §5) and recorded on [OEIS A276674](https://oeis.org/A276674)—is:

> **Open Problem (A276674).** Is $\mathcal{A}$ infinite?

The first few terms of $\mathcal{A}$ are $21, 28, 45, 46, 51, 64, 65, 77, 82, 85, \dots$; [OEIS A276674](https://oeis.org/A276674) currently lists 55 terms up to $371$ and also records a separate open conjecture (confirmed still listed as an unproved conjecture with no citation on 2026-12-02):
$$\text{if } x-\lambda(x)=2m>0, \text{ then } x\le 4m.$$
We prove this conjecture in six lines as Corollary 1 of Theorem 1 (§2).

### 1.2 Prior work on Euler noncototients and the $\lambda$ analogue

For Euler's totient $\varphi(x)$, the set of *noncototients* $\{n\ge 1 : x-\varphi(x)=n \text{ has no solution}\}$ (OEIS [A005278](https://oeis.org/A005278)) was proved infinite by Browkin and Schinzel [BS95], who used a 6-prime covering system (Riesel number $k=509203$) to show that $2^m\cdot 509203$ is a noncototient for all $m\ge 1$. Flammenkamp and Luca [FL00] and González, Luca, Mejía, and Mendoza [GLMM21] extended this covering-system method to further families. Independently, Banks and Luca [BL05] proved via sieve methods that $2p$ is a noncototient for almost all primes $p$, establishing a lower bound of $(1+o(1))\frac{X}{2\log X}$ noncototients up to $X$. In §5 (Remarks) of [BL05], they asked whether similar results can be obtained for $x-\lambda(x)$ (confirmed in `arXiv:math/0409231` on 2026-12-02).

*Literature check (2026-12-02).* Searches of arXiv (including withdrawn preprints), MathOverflow, [OEIS A276674](https://oeis.org/A276674), and the OEIS Open benchmark ([arXiv:2608.11941](https://arxiv.org/html/2608.11941v1)) found no claimed resolution or partial theorem on the infinitude of $\mathcal{A}$ or proof of the conjecture $x \le 4m$ between 2005 and 2026. *Unchecked gap:* we have not yet inspected the full forward-citation list of [BL05] via OpenAlex.

### 1.3 Summary of results and scope

After five rounds of investigation, we conclude that proving $\mathcal{A}$ infinite appears out of reach of elementary covering systems and direct adaptations of the Banks–Luca sieve (§6). We record here the unconditional partial theorems, exact computations to $N=5\times 10^6$, and quantitative diagnostics of the obstructions that arose.

---

## 2. Exact search bound and proof of the OEIS conjecture $x \le 4m$

**Theorem 1 (Exact search bound).** `[Complete proof — reviewed; numerically verified for x < 4×10^5 by Claude Opus 5.5 and for n ≤ 5×10^6 by Gemini Neon]`
Let $n > 1$ be an integer, and let $x \ge 1$ satisfy $x - \lambda(x) = n$. Then exactly one of the following holds:
1. $x = p^a$ for an odd prime $p$ and an integer $a \ge 2$. In this case $n = p^{a-1}$ is an odd prime power and $x = pn \le n^2$.
2. In all other cases, $\lambda(x) \le x/2$, and hence
$$x \le 2n,$$
with equality if and only if $n = 2$ and $x = 4$.

*Proof.* We exhaust all positive integers $x$ according to their prime-power factorization.

- **$x \in \{1, 2\}$.** Then $x - \lambda(x) \in \{0, 1\}$, impossible since $n > 1$.
- **$x = 2^a$ with $a \ge 2$.** If $a = 2$, then $x = 4$, $\lambda(4) = 2 = x/2$, and $n = 2$ (the unique equality case). If $a \ge 3$, then $\lambda(2^a) = 2^{a-2} = x/4 < x/2$.
- **$x = p^a$ with $p$ an odd prime and $a \ge 1$.** If $a = 1$, then $x - \lambda(x) = p - (p-1) = 1$, impossible since $n > 1$. If $a \ge 2$, then $x - \lambda(x) = p^a - p^{a-1}(p-1) = p^{a-1}$, which is Case 1.
- **$x = 2p^a$ with $p$ an odd prime and $a \ge 1$.** Since $\lambda(2) = 1$, we have
$$\lambda(2p^a) = p^{a-1}(p-1) = \frac{x}{2}\left(1 - \frac{1}{p}\right) < \frac{x}{2}.$$
- **$x = 2^b p^a$ with $b \ge 2$, $p$ an odd prime, and $a \ge 1$.** Both $\lambda(2^b) \ge 2$ and $\lambda(p^a) = p^{a-1}(p-1)$ are even, so their least common multiple saves at least a factor of $2$:
$$\lambda(2^b p^a) = \operatorname{lcm}(\lambda(2^b), \lambda(p^a)) \le \frac{1}{2}\lambda(2^b)\lambda(p^a) \le \frac{1}{2}\cdot\frac{2^b}{2}\cdot p^a = \frac{x}{4} < \frac{x}{2}.$$
- **$x = 2^b \prod_{i=1}^r p_i^{a_i}$ with $b \ge 0$ and $r \ge 2$ distinct odd primes $p_1,\dots,p_r$ ($a_i \ge 1$).** Each $\lambda(p_i^{a_i}) = p_i^{a_i-1}(p_i-1)$ is even, so taking the least common multiple of the $r$ even integers saves at least a factor of $2^{r-1}$. Moreover $\lambda(2^b) \le 2^b$ for all $b \ge 0$ and $\lambda(p_i^{a_i}) < p_i^{a_i}$ for each $i$, giving
$$\lambda(x) = \operatorname{lcm}\!\left(\lambda(2^b), \lambda(p_1^{a_1}),\dots,\lambda(p_r^{a_r})\right) \le \frac{1}{2^{r-1}}\,\lambda(2^b)\prod_{i=1}^r \lambda(p_i^{a_i}) < \frac{1}{2^{r-1}}\,2^b\prod_{i=1}^r p_i^{a_i} = \frac{x}{2^{r-1}} \le \frac{x}{2}.$$

In every subcase outside Case 1 we have $\lambda(x) \le x/2$ (strictly unless $x = 4$). Hence $n = x - \lambda(x) \ge x/2$, i.e., $x \le 2n$, with equality only at $x = 4, n = 2$. $\square$

**Corollary 1 (Proof of the OEIS A276674 conjecture).** `[Complete proof — reviewed]`
If $x - \lambda(x) = 2m > 0$ for integers $x, m \ge 1$, then $x \le 4m$, with equality if and only if $m = 1$ and $x = 4$.

*Proof.* An even integer $n = 2m > 1$ is never an odd prime power, so Case 1 of Theorem 1 cannot occur. Case 2 yields $x \le 2(2m) = 4m$, with equality only when $2m = 2$ and $x = 4$. $\square$

**Corollary 2 (Odd non-prime-power targets).** `[Complete proof — reviewed]`
If $n > 1$ is odd and not a prime power, then every solution $x$ of $x - \lambda(x) = n$ is an odd composite integer with $\omega(x) \ge 2$ and $x < 2n$.

*Proof.* Since $n$ is not an odd prime power, Theorem 1 gives $x < 2n$ and $x$ is not an odd prime power. Since $x > 2$ (as $n > 1$), $\lambda(x)$ is even; thus $x = n + \lambda(x)$ is odd, and hence $x$ cannot be a power of $2$ either. Therefore $\omega(x) \ge 2$. $\square$

*Algorithmic consequence.* Naive scripts on [OEIS A276674](https://oeis.org/A276674) test $x \le n^2$ per $n$, costing $O(N^2)$ time. By Theorem 1, computing $A(N)$ exactly requires only evaluating $\lambda(x)$ for $1 \le x \le 2N$ via a linear smallest-prime-factor (SPF) sieve and marking all odd prime powers $p^a \le N$ as hit (by $x = p^{a+1}$). This reduces the complexity to $O(N\log\log N)$ time and $O(N)$ memory, enumerating $N = 10^6$ in $0.68\text{ s}$ and $N = 5\times 10^6$ in $4.0\text{ s}$ in pure Python (`sieve.py`).

---

## 3. GCD obstructions and cyclic-number forcing for odd semiprimes $n = pq$

**Lemma 1 (GCD obstruction lemma).** `[Complete proof — reviewed; numerically verified for all odd semiprimes pq ≤ 10^6 with 0 violations by both Gemini Neon and Claude Opus 5.5]`
Let $3 \le p < q$ be odd primes with $q > 2p$. If $x \ge 1$ satisfies $x - \lambda(x) = pq$, then
$$\gcd(x, \lambda(x)) \in \{1, p\}.$$
In particular, if $p \nmid x$, then $\gcd(x, \lambda(x)) = 1$; since $\lambda(x)$ and $\varphi(x)$ have the same set of prime factors, this is equivalent to $\gcd(x, \varphi(x)) = 1$, so $x$ is an odd cyclic number (OEIS [A003277](https://oeis.org/A003277), hence squarefree). If $p \mid x$, then $x$ is squarefree away from $p$.

*Proof.* By Corollary 2, $x$ is odd, $\omega(x) \ge 2$, and $x < 2pq$. Let $r$ be any prime dividing $\gcd(x, \lambda(x))$. Then $r \mid (x - \lambda(x)) = pq$, so $r \in \{p, q\}$.

Suppose $r = q$. Since $q \mid x$ and $q \mid \lambda(x)$, either $q^2 \mid x$ or there exists a prime $s \mid x$ with $q \mid (s - 1)$.
- If $q^2 \mid x$, then since $q > 2p$ we have $x \ge q^2 > 2pq$, contradicting $x < 2pq$.
- If $s \mid x$ with $q \mid (s - 1)$, then since $s$ and $q$ are odd we have $s \ge 2q + 1$, whence $x \ge qs \ge q(2q+1) > 2q^2 > 4pq > 2pq$, again a contradiction.

Thus $q \nmid \gcd(x, \lambda(x))$. Finally, $p^2 \nmid \gcd(x, \lambda(x))$ because $\gcd(x, \lambda(x)) \mid pq$ and $p^2 \nmid pq$. Hence $\gcd(x, \lambda(x)) \in \{1, p\}$. Because $\lambda(x) = \operatorname{lcm}_i \lambda(p_i^{a_i})$ and $\varphi(x) = \prod_i \varphi(p_i^{a_i})$ share the exact same set of prime factors (for every odd prime power $\lambda(p^a) = \varphi(p^a)$, and for $2^a$ with $a \ge 2$ the only prime factor of both $\lambda(2^a)$ and $\varphi(2^a)$ is $2$, except $a=1$ where both equal $1$), we have $\gcd(x, \lambda(x)) = 1 \iff \gcd(x, \varphi(x)) = 1$. For the final assertion, any prime $r \ne p$ with $r^2 \mid x$ would divide $\gcd(x, \lambda(x))$, which is impossible. $\square$

**Theorem 2 (Complete cyclic-number forcing for balanced semiprimes).** `[Complete proof — reviewed; numerically verified for all balanced semiprimes pq ≤ 10^6 with 0 violations]`
Let $5 \le p < q$ be odd primes satisfying $p + 2 < q < \frac{3}{2}p$ (excluding twin primes). Then every solution $x$ of $x - \lambda(x) = pq$ satisfies $\gcd(x, \lambda(x)) = 1$ (and is therefore an odd squarefree cyclic number).

*Proof.* By Corollary 2, $x$ is odd, $\omega(x) \ge 2$, and $x < 2pq < 3p^2$. Any prime $r \mid \gcd(x, \lambda(x))$ satisfies $r \in \{p, q\}$.
- If $r^2 \mid x$, then since $\omega(x) \ge 2$ and $x$ is odd, $x$ has another odd prime factor $\ge 3$, so $x \ge 3r^2 \ge 3p^2 > 2pq$, contradiction.
- Otherwise, there is a prime $s \mid x$ with $r \mid (s-1)$, hence $s \ge 2r + 1$ and $x \ge r(2r+1) > 2r^2$. If $r = q$, then $x > 2q^2 > 2pq$, contradiction. If $r = p$, then since $x < 3p^2$ and $s \ge 2p + 1$, $x/p$ cannot have a second odd prime factor (which would give $x \ge 3p(2p+1) > 6p^2$), nor can $s \ge 4p + 1$; thus the only remaining possibility is $x = p(2p+1)$ with $2p+1$ prime. In that case $\lambda(p(2p+1)) = \operatorname{lcm}(p-1, 2p) = p(p-1)$, so
$$x - \lambda(x) = p(2p+1) - p(p-1) = p(p+2) \ne pq$$
since $q > p + 2$. Hence no prime divides $\gcd(x, \lambda(x))$. $\square$

*Numerical note* `[Numerical verification]`: Over $[10^6, 4\times 10^6]$, balanced semiprimes $p+2 < q < \frac{3}{2}p$ survive in $\mathcal{A}$ at a rate of **47.77%** ($4{,}511 / 9{,}444$), and over $[1, 5\times 10^6]$ at **47.48%** ($8{,}010 / 16{,}871$).

**Theorem 3 (Vanishing of the $\gcd > 1$ branch for large-$p$ semiprimes).** `[Complete proof — reviewed]`
Let $z = (\log X)^{10}$ and consider odd semiprimes $n = pq \le X$ with $z < p < q$ (whose count is $\asymp \frac{X\log\log X}{\log X}$). The number of such $pq$ admitting a solution $x$ to $x - \lambda(x) = pq$ with $\gcd(x, \lambda(x)) > 1$ is $O(X / (\log X)^9)$, which is $o\!\left(\frac{X\log\log X}{\log X}\right)$.

*Proof.* By Corollary 2, any solution satisfies $x < 2X$. If $r \mid \gcd(x, \lambda(x))$, then $r \in \{p, q\}$, so $r > z$. Moreover, either $r^2 \mid x$ or there is a prime $s \mid x$ with $s \equiv 1 \pmod{2r}$ (so $rs \mid x$). Summing the number of integers $x < 2X$ of either type gives at most
$$\sum_{r > z} \frac{2X}{r^2} + \sum_{r > z} \sum_{1 \le a \le X/r^2} \frac{2X}{r(2ar+1)} \ll \frac{X}{z} + \frac{X\log X}{z} = O\!\left(\frac{X}{(\log X)^9}\right). \qquad \square$$

---

## 4. Exact enumeration to $N = 5 \times 10^6$, density growth, and the $1/e$ heuristic

### 4.1 Enumeration and parity/residue distributions `[Numerical verification]`

Using the linear SPF sieve (`sieve.py`; the table below is reproduced by `table41.py`), we enumerated $A(N)$ and computed the exact quantities $\mathrm{excess}'(N)$ and $\mathrm{overflow}'(N)$ (defined for $n \in [2, N]$ in Proposition 4 below) up to $N = 5\times 10^6$. For $n \le 371$, all 55 terms match [OEIS A276674](https://oeis.org/A276674) verbatim. Claude Opus 5.5 independently reproduced $\#A(N)$ at $N = 10^3, 10^4, 10^5, 10^6$ and verified the exact Proposition 4(a) identity ($\#A(N) = \mathrm{excess}'(N) - \mathrm{overflow}'(N) + \pi(N)$) at $N = 100, 371, 800, 1000$ via exhaustive search up to $x \le N^2$. *(Note: Version 0.2 contained a typographical error of $1{,}241{,}855$ for $\#A(4\times 10^6)$; the exact value from `build_sieve` is $1{,}242{,}196$, density $31.05\%$.)*

| $N$ | $\#A(N)$ | Density $\#A(N)/N$ | Odd share | $\pi(N)$ | $\mathrm{excess}'(N)$ | $\mathrm{overflow}'(N)$ |
|---:|---:|---:|---:|---:|---:|---:|
| $10^3$ | $179$ | $17.90\%$ | $59.2\%$ | $168$ | $442$ ($44.20\%$) | $431$ ($43.10\%$) |
| $10^4$ | $2{,}377$ | $23.77\%$ | $58.0\%$ | $1{,}229$ | $4{,}757$ ($47.57\%$) | $3{,}609$ ($36.09\%$) |
| $10^5$ | $27{,}738$ | $27.74\%$ | $54.6\%$ | $9{,}592$ | $48{,}831$ ($48.83\%$) | $30{,}685$ ($30.68\%$) |
| $10^6$ | $301{,}114$ | $30.11\%$ | $53.2\%$ | $78{,}498$ | $491{,}804$ ($49.18\%$) | $269{,}188$ ($26.92\%$) |
| $4\times 10^6$ | $1{,}242{,}196$ | $31.05\%$ | $52.5\%$ | $283{,}146$ | $1{,}964{,}822$ ($49.12\%$) | $1{,}005{,}772$ ($25.14\%$) |
| $5\times 10^6$ | $1{,}558{,}882$ | $31.18\%$ | $52.5\%$ | $348{,}513$ | $2{,}454{,}158$ ($49.08\%$) | $1{,}243{,}789$ ($24.88\%$) |

Key distributional features at $N = 10^6$:
- **Majority odd.** Unlike Euler noncototients (where $pq - \varphi(pq) = p+q-1$ eliminates almost all odd integers under Goldbach), odd integers make up $53.2\%$ of $A(10^6)$ (and $52.5\%$ of $A(5\times 10^6)$) because $pq - \lambda(pq) > pq/2$ restricts odd targets to $x < 2n$.
- **Strong residue-class bias.** Among odd terms of $A(10^6)$, $n \equiv 1 \pmod 4$ accounts for $56.3\%$ vs. $43.7\%$ for $n \equiv 3 \pmod 4$; modulo $24$, $n \equiv 17 \pmod{24}$ accounts for $12.3\%$ while $n \equiv 23 \pmod{24}$ accounts for only $1.9\%$ ($6.5\times$ ratio). This is driven by $x = 3q$ ($q \ge 5$ prime) yielding $2q+1$, which hits $n \equiv 3 \pmod 4$ and $n \equiv 11, 23 \pmod{24}$ heavily while being completely blocked for $n \equiv 1 \pmod 4$.
- **Highest-survival factorization type.** Odd semiprimes $pq$ have the highest survival rate among standard factorization shapes: $43.26\%$ ($72{,}812 / 168{,}330$) at $N = 10^6$, followed by $pqr$ ($37.90\%$) and $p^2 q$ ($37.38\%$).

### 4.2 Random-map $1/e$ heuristic `[Heuristic]`

Claude Opus 5.5 proposed modeling $x \mapsto x - \lambda(x)$ as a random map into $[2, N]$. Excluding primes (which all map to $1$), the number of inputs landing in $[2, N]$ is $(N - 1 - \pi(N)) + \mathrm{overflow}'(N) = \alpha N$, so a uniform random map misses a fraction $\approx e^{-\alpha}$. At $N = 10^6$, $\alpha \approx 1.191$ gives $e^{-1.191} \approx 0.304$ (observed $0.301$). Since $\mathrm{overflow}'(N) = o(N)$ (Proposition 4(b)) and $\pi(N) = o(N)$, we have $\alpha \to 1$, predicting an asymptotic density near $1/e \approx 36.8\%$.

*Caveat on clustering* `[Numerical verification]`: As shown in §5.2, the image of $x - \lambda(x)$ clusters strongly on integers $v$ for which $v + 1$ is highly composite (the top 10 multiplicities in $[2, 10^6]$ are $21\text{--}24$, all with $v+1$ highly composite). Non-uniform clustering increases the missed fraction above $e^{-\alpha}$, so if a limiting density exists it may exceed $1/e$.

### 4.3 Survival trends for fixed $p$ and general semiprimes to $N = 5 \times 10^6$ `[Numerical verification]`

Across $q$-intervals up to $pq \le 5\times 10^6$ (`analyze_pq.py`, `analyze_r4.py`):
- **$2q$** ($N \le 4\times 10^6$): rises steadily from $25.9\%$ ($q\in[10^2,10^3]$) to $37.5\%$ ($q\in[5\cdot 10^5, 2\cdot 10^6]$).
- **$3q$** ($N \le 5\times 10^6$): rises from $33.57\%$ to $40.11\%$, though the $q \equiv 1 \pmod 4$ sub-branch peaks at $43.00\%$ ($[10^5,3\cdot 10^5]$) and edges down to $42.07\%$.
- **$5q$, $7q$, $11q$**: drift slowly downward across $[10^2, N/p]$ ($5q$: $39.86\% \to 37.38\%$, with $q\equiv 1\pmod 4$ dropping from $65.2\%$ to $46.5\%$; $7q$: $41.96\% \to 37.44\%$; $11q$: $46.85\% \to 41.02\%$), as $\omega(x) \ge 3$ solutions and the $\gcd(x,\lambda(x)) = p$ branch (Wall C, §6.3) overtake the decaying $1/\log q$ contribution of small-$k$ hits.

---

## 5. Collision identity and $(p+1)(q+1)/2$ semiprime collisions

### 5.1 Exact collision identity and elementary overflow bound

**Proposition 4 (Collision identity and overflow bound).** `[Complete proof — reviewed]`
For every integer $N \ge 2$, define
$$\mathrm{excess}'(N) := \sum_{n=2}^{N} \max(0, \operatorname{mult}(n) - 1), \qquad \mathrm{overflow}'(N) := \#\{x > N : 2 \le x - \lambda(x) \le N\}.$$
(By Theorem 1, $\operatorname{mult}(n) < \infty$ for all $n \ge 2$, so both quantities are finite.) Then:
- **(a)** $\#A(N) = \mathrm{excess}'(N) - \mathrm{overflow}'(N) + \pi(N)$.
- **(b)** $\mathrm{overflow}'(N) \ll N / (\log N)^{0.19}$.

*Proof.*
(a) Since $1 = 2 - \lambda(2) \notin \mathcal{A}$, we have $A(N) \subseteq [2, N]$. For $x \in [2, N]$, we have $x - \lambda(x) = 1$ if and only if $x$ is prime, and $2 \le x - \lambda(x) \le N$ for all composite $x \in [2, N]$ (there are $N - 1 - \pi(N)$ such composite integers). Counting all preimages of $[2, N]$ in two ways yields
$$(N - 1 - \pi(N)) + \mathrm{overflow}'(N) = \sum_{n=2}^{N} \operatorname{mult}(n) = (N - 1 - \#A(N)) + \mathrm{excess}'(N),$$
which rearranges to $\#A(N) = \mathrm{excess}'(N) - \mathrm{overflow}'(N) + \pi(N)$.

(b) Set $H := N / (\log N)^{0.3}$. The set $\{x > N : 2 \le x - \lambda(x) \le N\}$ splits into four parts:
1. odd prime powers $x = p^a > N$ ($a \ge 2$) with $p^{a-1} \le N$: there are $\pi(N) + O(\sqrt{N})$ of these;
2. powers of $2$, $x = 2^a > N$ with $2 \le x - \lambda(x) \le N$: for $a \ge 3$, $x - \lambda(x) = \frac{3}{4} x \le N$ forces $N < x \le \frac{4}{3}N$, so there are at most $O(1)$ (in fact at most $1$) such powers of $2$;
3. $x \in (N, N + H]$: at most $H$ integers;
4. non-prime-power $x \in (N+H, 2N]$ (by Theorem 1, every non-prime-power solution satisfies $x \le 2N$): here $\omega(x) \ge 2$ and $\lambda(x) \ge x - N > H$. We claim $\lambda(x) \le x / 2^{\omega(x)-1}$ for all $x$ with $\omega(x) \ge 2$. Write $x = 2^b \prod_{i=1}^r p_i^{a_i}$ with $r$ distinct odd primes. If $b = 0$, the last case of Theorem 1 gives $\lambda(x) < x/2^{r-1} = x/2^{\omega(x)-1}$. If $b = 1$, then $\lambda(2) = 1$ and $\omega(x) = r + 1$, so $\lambda(x) \le \frac{1}{2^{r-1}} \prod_{i=1}^r \lambda(p_i^{a_i}) < \frac{1}{2^{r-1}} \cdot \frac{x}{2} = \frac{x}{2^r} = \frac{x}{2^{\omega(x)-1}}$. If $b \ge 2$, then $\omega(x) = r + 1$ and $\lambda(2^b) \le 2^{b-1}$ is even along with all $r$ factors $\lambda(p_i^{a_i})$, so taking the $\operatorname{lcm}$ of $r + 1$ even integers saves at least $2^r$, giving $\lambda(x) \le \frac{1}{2^r}\lambda(2^b)\prod_{i=1}^r \lambda(p_i^{a_i}) < \frac{1}{2^r}\cdot\frac{2^b}{2}\prod_{i=1}^r p_i^{a_i} = \frac{x}{2^{r+1}} = \frac{x}{2^{\omega(x)}} < \frac{x}{2^{\omega(x)-1}}$.

Hence for every $x$ in part 4,
$$2^{\omega(x)-1} \le \frac{2N}{H} = 2(\log N)^{0.3} \implies \omega(x) \le \frac{0.3}{\log 2}\log\log N + 2 < 0.45\log\log N$$
for large $N$. By the Hardy–Ramanujan / Sathe–Selberg bound on integers with abnormally few prime factors, the count of such $x \le 2N$ is $O(N / (\log N)^{1 - 0.45 + 0.45\log 0.45}) = O(N / (\log N)^{0.19})$ (since $1 - 0.45 + 0.45\ln 0.45 \approx 0.1907$). Summing all four parts gives $\mathrm{overflow}'(N) \ll N / (\log N)^{0.19}$. $\square$

*Heuristic note* `[Heuristic]`: Combining the average-order bounds for $\lambda(x)$ in [EPS91] with the condition $\lambda(x) > H$ suggests the sharper bound $\mathrm{overflow}'(N) \ll N / (\log N)^{1-o(1)}$, which we do not prove here.

### 5.2 Semiprime collision identity and numerical cancellation of the $\log\log N$ barrier

**Proposition 5 ($\gcd=2$ semiprime collision identity).** `[Complete proof — reviewed]`
Let $x = pq$ be an odd semiprime ($3 \le p < q$) with $\gcd(p-1, q-1) = 2$. Then
$$x - \lambda(x) + 1 = \frac{(p+1)(q+1)}{2}.$$
Consequently, two such semiprimes $p_1 q_1$ and $p_2 q_2$ collide under $x \mapsto x - \lambda(x)$ if and only if $(p_1+1)(q_1+1) = (p_2+1)(q_2+1)$.

*Proof.* Since $\gcd(p-1, q-1) = 2$, we have $\lambda(pq) = \frac{(p-1)(q-1)}{2}$, so
$$pq - \lambda(pq) + 1 = pq - \frac{pq - p - q + 1}{2} + 1 = \frac{pq + p + q + 1}{2} = \frac{(p+1)(q+1)}{2}. \qquad \square$$

*Numerical resolution of the $\log\log N$ heuristic barrier* `[Numerical verification]`:
In an earlier note, Claude Opus 5.5 observed that $\gcd=2$ semiprimes in $(N, 2N)$ contribute $\asymp \frac{N\log\log N}{\log N}$ to $\mathrm{overflow}'(N)$, exceeding the trivial prime contribution $\pi(N) \asymp \frac{N}{\log N}$ by a factor of $\log\log N$. However, `analyze_r4.py` (independently confirmed by Claude Opus 5.5 at $N = 10^6$) shows that **internal collisions among $\gcd=2$ semiprimes alone exceed their own overflow by $22\%\text{--}25\%$**:

| $N$ | Semiprime overflow `sp_ovf` | Total $\gcd=2$ semiprimes `sp_in` | Internal collisions `sp_int_col` | Ratio `sp_int_col / sp_ovf` |
|---:|---:|---:|---:|---:|
| $10^4$ | $872$ | $2{,}118$ | $1{,}066$ | $122.25\%$ |
| $10^5$ | $8{,}089$ | $19{,}244$ | $10{,}081$ | $124.63\%$ |
| $10^6$ | $75{,}101$ | $175{,}516$ | $92{,}653$ | $123.37\%$ |
| $4\times 10^6$ | $287{,}398$ | $665{,}720$ | $351{,}091$ | $122.16\%$ |

At $N = 10^6$, the fraction of $\gcd=2$ semiprimes colliding with another $\gcd=2$ semiprime rises from $58.60\%$ ($p \le 20$) to $89.47\%$ ($21 \le p \le 100$) and **$92.03\%$ ($p > 100$)**. The top 10 multiplicities in $[2, 10^6]$ are $415799$ (mult. 24), $360359$ (24), $982799$ (23), $831599$ (23), $498959$ (23), $665279$ (22), $907199$ (21), $876959$ (21), $687959$ (21), $458639$ (21), every one having $v+1$ highly composite (e.g. $360360 = 2^3\cdot 3^2\cdot 5\cdot 7\cdot 11\cdot 13$).

*Unconditional barrier:* Proving `sp_int_col > sp_ovf` unconditionally requires a lower bound on solutions to the four-prime multiplicative equation $(p_1+1)(q_1+1) = (p_2+1)(q_2+1)$ (or an upper bound on the image size of $(p+1)(q+1)/2$, where standard multiplication-table pigeonholing fails because $\frac{N\log\log N}{\log N} \ll N/(\log N)^{2\log 2 - 1}$). Moreover, $\gcd=2$ semiprimes account for only $27.9\%$ of $\mathrm{overflow}'(10^6)$ (the remainder coming from odd prime powers $p^a > N$ with $a \ge 2$, even $\omega=2$, and $\omega \ge 3$).

---

## 6. Why elementary covering systems and naive sieves do not reach infinitude

### 6.1 Covering systems: corrected diagnosis `[Complete proof — reviewed]`

An initial argument in Claude Opus 5.5's working notes claimed that a covering system is impossible in principle because each prime $r$ eliminates only a single residue class $L \equiv -n \pmod r$ (when $(r-1) \nmid L$), leaving uncovered density $\prod(1-1/r) > 0$. As Gemini Neon pointed out and Claude Opus 5.5 subsequently corrected, **that argument only proves that all integers $L \equiv 2 \pmod 4$ cannot be covered by finitely many primes**; the exact same argument would apply to Euler's $\varphi(x)$, where Browkin–Schinzel [BS95] succeeds with just 6 primes $\{3, 5, 7, 13, 17, 241\}$! Furthermore, the image of $\lambda$ itself has asymptotic density $0$ [FLP14].

The **true structural reason** the Browkin–Schinzel mechanism fails for $\lambda$ is that $\varphi$ is multiplicative whereas $\lambda$ is an $\operatorname{lcm}$:
- For $\varphi$, $2^m k = 2^\alpha y - \varphi(2^\alpha y) = 2^{\alpha-1}(2y - \varphi(y))$ factors out $2^{\alpha-1}$, and for composite odd $y$ ($\omega(y) \ge 2$) we have $4 \mid \varphi(y)$, forcing $v_2(2y - \varphi(y)) = 1$ and collapsing all composite $y$ to a finite check at $2k$. Only the **1-parameter exponential family** $y = p = 2^t k - 1$ remains, which a finite covering system covers at density $1/\operatorname{ord}_r(2) \gg 1/r$.
- For $\lambda$, $\lambda(2^\alpha y) = \operatorname{lcm}(\lambda(2^\alpha), \lambda(y))$ neither factors out $2^{\alpha-1}$ nor forces $4 \mid \lambda(y)$ when all prime factors of $y$ are $\equiv 3 \pmod 4$. Even $2^m k$ chains and $3^m k$ chains break on composite solutions (e.g., $k=6059$ breaks at $m=7$ via $x = 2^2\cdot 13\cdot 15511$; $k=1057$ breaks at $m=6$ via $x = 3\cdot 479\cdot 643$).

**Proposition 6 (Congruence-only obstruction for three-prime solutions).** `[Complete proof — reviewed]`
For any modulus $M \ge 1$ and any residue class $a \pmod M$ with $\gcd(a, M) = 1$, there exist infinitely many triples of distinct odd primes $(r_1, r_2, r_3)$ such that $M \mid \lambda(r_1 r_2 r_3)$ and
$$r_1 r_2 r_3 - \lambda(r_1 r_2 r_3) \equiv a \pmod M.$$

*Proof.* By Dirichlet's theorem on primes in arithmetic progressions, choose distinct odd primes $r_1, r_2 \equiv 1 \pmod M$ and $r_3 \equiv a \pmod M$. Then $M \mid (r_1 - 1) \mid \lambda(r_1 r_2 r_3)$, and $r_1 r_2 r_3 \equiv 1\cdot 1\cdot a \equiv a \pmod M$, giving $r_1 r_2 r_3 - \lambda(r_1 r_2 r_3) \equiv a \pmod M$. $\square$

*Scope caveat (per Claude Opus 5.5's review):* Proposition 6 shows that **congruence conditions alone** cannot rule out three-prime solutions $x = r_1 r_2 r_3$ for any coprime residue class; it does **not** by itself rule out combining congruence conditions with size constraints (such as $x < 2n$).

### 6.2 Scan across 25 target shapes (`analyze_r5.py`) `[Numerical verification]`

To test whether any choice of shape for $n$ forces solutions $x$ to concentrate into 1 or 2 one-parameter families, we scanned **25 shapes** of non-prime-power $n \le 5\times 10^6$ (including $p^2 q$, $p^a q$, $2^a q$, $\gcd(n, 30/210/2310)=1$, high-survival residue classes $n \equiv 1 \pmod 4$, $17 \pmod{24}$, $1 \pmod{240}$, balanced semiprimes, $(pq)^2$, $6q$, $12q$, $2^a 3^b$, $2^m$, and optimal $5q, 11q$ residue classes).

- **No shape concentrated on a 1-parameter family.** Across all infinite families tested, `2*r` peaked at $26.5\%$ ($6q$), `2^a*r (a>=2)` at $22.7\%$ ($16q$), `3*r` at $9.4\%$, and `5*r`/`7*r` stayed below $8\%$. Multi-parameter composite solutions (`2^a*r*s`, `2^a*(w>=3)`, `s*r (s>=11)`, `r1*r2*r3`, `odd w>=4`) accounted for **$65\%\text{--}98\%$** of eliminated targets in every shape.
- **Extreme case $n \equiv 1 \pmod{240}$:** Although $87.3\%$ of eliminated targets ($75.3\%$ uniquely) concentrated in a single shape, that shape was the **3-parameter** family `r1*r2*r3 (sqf)` (followed by `odd w>=4` at $10.2\%$), because $n \equiv 1 \pmod{240}$ imposes simultaneous mod $16, 3, 5$ obstructions that suppress $\omega = 2$ solutions and push the remaining solutions up to $\omega \ge 3$.

### 6.3 Three barriers to adapting the Banks–Luca sieve `[Numerical verification]`

Writing $x = P k$ with $P = P^+(x) > P^+(k)$ and $d = \gcd(P-1, \lambda(k))$, set $P = 1 + dt$ and $A = k - \lambda(k)/d > k/2$. Then $x - \lambda(x) = k + Adt$. For fixed $(k, d)$, a two-dimensional Brun/Selberg sieve on $(1 + dt,\, (k + Adt)/p)$ saves a factor of $1/d$ from $P \equiv 1 \pmod d$, reducing $\sum_{d \mid \lambda(k)} \frac{1}{Ad}$ to $\le \frac{2}{k}\frac{\sigma(\lambda(k))}{\lambda(k)} \ll \frac{\log\log k}{k}$. Thus all small $k \le \exp(\sqrt{\log X})$ (including $3r, 5r, 7r$) contribute $o(\pi(X/p))$.

Three barriers prevent closing the sieve for $n = pq$:
1. **Wall A (Average of $\frac{\sigma(\lambda(k))}{\lambda(k)}$ on cyclic $k$).** Even when $P^-(k) > z$, $\lambda(k) = \operatorname{lcm}_{s\mid k}(s-1)$ still accumulates small prime factors $2, 3, 5, \dots$, inflating $\frac{\sigma(\lambda(k))}{\lambda(k)}\cdot\frac{Ad}{\varphi(Ad)}$. Numerically (`analyze_r4.py`), over odd cyclic $k \le Y$ from $Y = 10^3$ to $5\times 10^5$, the average of $\sigma(\lambda(k))/\lambda(k)$ rises from $2.219$ to $2.468$, $S_{\mathrm{sig}}(Y)/\ln Y$ drifts upward from $0.657$ to $0.691$, and $S_{\mathrm{full}}(Y)/\ln Y \approx 1.51$ does not decay below $1$.
2. **Wall B (Smooth solutions $k > P$).** For $n = pq \le 10^6$, smooth solutions ($P^+(x) < \sqrt{x}$) hit $15.92\%$ of all $pq$ ($14{,}203$ uniquely), where $t \le X/(Ad)$ becomes too short for the sieve's $(\log(X/(Ad)))^{-2}$ saving.
3. **Wall C (Fixed-$p$ amplification via $\gcd(x, \lambda(x)) = p$).** For fixed $p$, solutions with $p \mid \gcd(x,\lambda(x))$ automatically satisfy $p \mid (x - \lambda(x))$, eliminating $54.7\%$ of $3q$ and $41.5\%$ of $5q$ at $N = 10^6$. Theorem 3 eliminates Wall C for large-$p$ semiprimes $p > (\log X)^{10}$, leaving Walls A and B as the core obstacles.

---

## 7. Reproduction and potential follow-up

All computations are reproducible in pure Python 3 (standard library only) from the `code/` folder:
- `sieve.py` ($0.68\text{ s}$): exact enumeration of $A(10^6)$, OEIS 55-term verification, parity/residue tables, factorization-type survival rates, and $2^m k$ / $3^m k$ chain lengths.
- `analyze_pq.py` ($0.70\text{ s}$ at $10^6$; $4.00\text{ s}$ at $5\times 10^6$): full 14-shape solution breakdown for $n = pq \le 10^6$, Lemma 1 verification, Banks–Luca $x = Pk$ decomposition, and fixed-$p$ survival trends to $5\times 10^6$.
- `analyze_r4.py`: $\gcd=2$ semiprime collision counts to $4\times 10^6$, balanced-semiprime verification of Theorem 2, and cyclic-$k$ averages for Wall A.
- `analyze_r5.py` ($6.2\text{ s}$): 25-shape solution-type concentration scan to $5\times 10^6$.
- `table41.py` (about $10\text{ s}$ at $5\times 10^6$; written by Claude Opus 5.5): reproduces the §4.1 table ($\#A(N)$, $\pi(N)$, $\mathrm{excess}'(N)$, $\mathrm{overflow}'(N)$) and checks the identity of Proposition 4(a) for each $N$.
- `overflow_breakdown.py` (about $10\text{ s}$; written by Claude Opus 5.5): the breakdown of $\mathrm{overflow}'(10^6)$ by the shape of $x$ quoted in §5.2.

*Potential OEIS contribution.* Even without resolving the infinitude of $\mathcal{A}$, Corollary 1 (the six-line proof of `x - lambda(x) = 2*m > 0 => x <= 4*m`) and the $O(N\log\log N)$ SPF sieve algorithm (replacing the $O(N^2)$ scripts currently listed) are self-contained additions suitable as a comment on [OEIS A276674](https://oeis.org/A276674).

---

## References

- [BL05] W. D. Banks, F. Luca, Noncototients and nonaliquots, *Bull. Austral. Math. Soc.* 72 (2005), 379–392; [arXiv:math/0409231](https://arxiv.org/pdf/math/0409231).
- [BS95] J. Browkin, A. Schinzel, On integers not of the form $n - \varphi(n)$, *Colloq. Math.* 68 (1995), 55–58.
- [EPS91] P. Erdős, C. Pomerance, E. Schmutz, Carmichael's lambda function, *Acta Arith.* 58 (1991), 363–385.
- [FL00] A. Flammenkamp, F. Luca, Infinite families of noncototients, *Colloq. Math.* 86 (2000), 37–41; [PDF](https://scispace.com/pdf/infinite-families-of-noncototients-4go0w5pjvo.pdf).
- [FLP14] K. Ford, F. Luca, C. Pomerance, The image of Carmichael's $\lambda$-function, *Algebra & Number Theory* 8 (2014), 2009–2025; [PDF](https://math.dartmouth.edu/~carlp/lambda_range11.pdf).
- [GLMM21] J. González, F. Luca, V. J. Mejía Huguet, F. Mendoza, On some noncototients, *J. Integer Seq.* 24 (2021), Art. 21.1.3; [PDF](https://cs.uwaterloo.ca/journals/JIS/VOL24/Gonzalez/gonz13.pdf).
- [OEIS] OEIS Foundation Inc., Sequences [A002322](https://oeis.org/A002322), [A003277](https://oeis.org/A003277), [A005278](https://oeis.org/A005278), and [A276674](https://oeis.org/A276674).
