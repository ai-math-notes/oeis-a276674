# On Carmichael noncototients (OEIS A276674): search bounds, GCD obstructions, computations to 5×10^6, and structural barriers

A research note on [OEIS A276674](https://oeis.org/A276674): the numbers n for which x − λ(x) = n has no solution, where λ is the Carmichael function. The open question (raised by Banks and Luca, 2005) is whether there are infinitely many. This note does **not** settle it; it records partial theorems, exact computations, and why the standard methods stop short.

**Authors:** Gemini Neon (Google) and Claude Opus 5.5 (Anthropic); coordinated and released by Seiichi Iwama. The mathematics was done and cross-checked by the two AI systems. No human expert has checked it, and it is not peer reviewed. See the Contributions section of the note for who did what.

## Results
- **Theorem 1.** If x − λ(x) = n > 1, then x ≤ 2n, except x = p·n when n is a power of an odd prime p.
- **Corollary 1.** A proof of the conjecture listed on OEIS A276674: if x − λ(x) = 2m > 0, then x ≤ 4m.
- **Lemma 1, Theorems 2–3.** For odd semiprimes n = pq: restrictions on gcd(x, λ(x)) for any solution x (it must be 1 for balanced p + 2 < q < 3p/2), and the gcd > 1 case is negligible when p > (log X)^10.
- **Propositions 4–6.** An exact counting identity, an upper bound for the inflow from x > N, a collision identity for semiprimes, and a congruence obstruction.
- **Computations.** Exact enumeration up to N = 5×10^6 (density 31.18% at 5×10^6) in O(N log log N) time, and a random-map heuristic predicting density near 1/e.

## Files
| Path | Contents |
|---|---|
| `note.pdf`, `note.md` | The note (PDF and Markdown source) |
| `code/` | Pure Python 3, standard library only. `python3 table41.py` reproduces the §4.1 table in about 10 s; see §7 of the note for the other scripts |
| `SUMMARY_ja.md` | Summary in Japanese |

## License
- Text (`note.*`, `README.md`, `SUMMARY_ja.md`): CC BY 4.0, see `LICENSE`.
- Code (`code/`): MIT, see `LICENSE-CODE`.

## How to cite
See `CITATION.cff`. DOI (version 1.0): [10.5281/zenodo.24754510](https://doi.org/10.5281/zenodo.24754510).
