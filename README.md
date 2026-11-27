# Every Quasiperfect Number Not Divisible by 3 Has at Least Ten Distinct Prime Factors

**Authors:** Shubham Barmase & Gemini 4 Neon

## Main Result
We prove unconditionally that every quasiperfect number $n$ ($\sigma(n) = 2n + 1$, $n = m^2$ odd) not divisible by $3$ satisfies
$$\omega(n) \ge 10,$$
improving the 44-year-old bound $\omega(n) \ge 9$ of Hagis and Cohen (1982).

## Repository Contents
- `quasiperfect_omega10.pdf` / `quasiperfect_omega10.tex` — Publication-ready 4-page manuscript.
- `Quasiperfect3Nmid.lean` — Zero-dependency Lean 4 (`v4.36.0`) kernel proofs of $\sigma(n) \equiv 3 \pmod{16}$, $\mathbb{Z}[\sqrt{-2}]$ mod-$8$ exponent laws, and exact integer seven-stem eliminations.
- `check_stems_9.py` — Exact `Fraction` verification of Cases 1–2 and recursive separation of all 477 straddling 8-stems (`0` unseparated infinite families).
- `solve_k9_pinned.py` & `close_partA.py` — Exhaustive exact `Fraction` closure of all 5,426 Part A concrete 9-tuples (`0` capped, `0` solutions).
- `close_partB.cpp` — OpenMP C++17 solver for all 1,277 Part B 8-stems (`1,179,781` candidates checked in `2.76s`, `518` borderlines verified in exact `Fraction` arithmetic with `0` capped, `0` solutions).

## Verification
```bash
python check_stems_9.py
python close_partA.py
g++ -O3 -fopenmp -std=c++17 close_partB.cpp -o close_partB && ./close_partB
```
Lean 4 verification (`leanprover/lean4:v4.36.0`):
```bash
lean Quasiperfect3Nmid.lean
```
