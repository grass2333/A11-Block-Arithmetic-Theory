# Single fixed-bridge rows with increased ascents: run length and defect count

**Status.** Proved and independently re-checked. Verifier run "V" (tasks 2a-2g) checked the proofs and re-ran the finite fronts with exact decisions. V6 re-checked the constants. The work is computer-assisted (the finite fronts and searches are listed below). Where the tail range `p >= 10^499` is needed, it uses either the repository's own Laurent specialisation or Theorem G with Rhin ([L_log_gap.md](L_log_gap.md)).

**Baselines in the repository.**
- Extension 6 (`thm:multidefect`) excludes a word if all positive increases fit in a cyclic span of at most `floor(3p/4)` blocks, i.e. if there is a run of at least `ceil(p/4)` unchanged base blocks.
- Its corollary excludes every word with **at most two** positive increases.
- Extension 5 (`thm:defect`) is the case of one increase.

## 0. Setting (repository notation)

One row is fixed. The row data `(A, b, J, j)` are:

| row | `(A, b, J, j)` |
|---|---|
| 0 | `(27, 32, 7, 7)` |
| 1 | `(27, 32, 6, 1)` |
| 2 | `(6561, 8192, 2016, 7)` |

Block `i` has its ascent increased by `t_i >= 0` (the repository's `n_i`). Its map is then `2^(d+t) y' = 3^(q+t) y + J 2^t`.

- `T = sum t_i`, and `k = #{i : t_i > 0}` (the number of "defects").
- `lambda = b/A`, `mu = 3/2`, `eta = ln lambda / ln mu`.
- `delta = (eta p - T) ln mu > 0`, `Delta = b^p 2^T - A^p 3^T`, `Tmax = floor(eta p)`.
- `theta0 = ln lambda / ln b`: `0.0490225` for rows 0, 1 and `0.0246385` for row 2.
- `Lam := -ln(1 - e^-delta)`.

Walk: `phi_x = x ln lambda - P_x ln mu`, where `P_x = t_0 + ... + t_(x-1)`.

For a defect `c` let `r_c` be the maximal zero run ending just before `c`. The repository's whole-cycle elimination gives:

```text
Lemma 1.  integral  =>  Delta | j F_c  for every defect c, with F_c a positive integer, and
          j F_c < Delta  <=>  j Sigma_c < A^(r_c + 1)(e^delta - 1),
          Sigma_c := sum over defects x in [c, c+p) of e^(phi_x - phi_c)(1 - mu^(-t_x)).
```

"Excluded by size" means that `j F_c < Delta` for some defect `c`.

## 1. Single-run theorem

```text
THEOREM S.  If some run of r consecutive unchanged blocks satisfies
       (r+1) ln b >= ln j + T ln mu + Lam            (equivalently j 3^T b^(p-r-1) <= Delta),
   the word is nonintegral.  Since T ln mu = p ln lambda - delta and Lam - delta <= ln(1/delta),
       r + 1 >= theta0 p + (ln j + ln(1/delta))/ln b      suffices.
```

*Proof.* Cut at the defect `c` that ends the run, so `s = p - r`. Then `F_c <= b^(s-1)(3^T - 2^T) < b^(p-r-1) 3^T`. This is the repository's own relaxation, used here without the restriction `s <= 3p/4`. Hence `j F_c < Delta`, which contradicts Lemma 1. QED

With Theorem G's row form `delta > ln mu/((a* + 2) p)`, the theorem reads `r + 1 >= theta0 p + (ln p)/ln b + c`. The constants below were rounded up:

| row | `p < 10^499` | `p < 10^150509` | all `p` (Rhin; or Laurent, with `O(ln^2 p)`) |
|---|---|---|---|
| 0 | `c = 2.9604642` | `c = 4.5048517` | `r+1 >= theta0 p + 3.8375688 ln p + 7.0477704` |
| 1 | `c = 2.3989932` | `c = 3.943381` (author) | `r+1 >= theta0 p + 3.83757 ln p + 6.48630` (author) |
| 2 | `c = 1.1819934` | `c = 1.9881680` | `r+1 >= theta0 p + 1.475988 ln p + 4.063115` |

So the repository's run length `ceil(p/4)` becomes about `0.049 p + O(ln p)` for rows 0, 1 and about `0.0246 p + O(ln p)` for row 2.

## 2. Defect-count theorem

```text
THEOREM K.  For every p and every positive-gap word of one row:
   row 0: at most 26 positive increases  =>  excluded by size;   at most 28  =>  nonintegral;
   row 1: at most 68 positive increases  =>  excluded by size;
   row 2: at most 420 positive increases =>  excluded by size.
 The increases t_i >= 1 may have any sizes and any arrangement.
```

The method has three parts.

**(i) Global-maximum cut.** Let `c_1` maximise `xT - pP_x` over defects. Then `M_(c_1) < delta`, and `r_(c_1) + 1 >= m`, where `m = 3` (rows 0, 1) or `2` (row 2).

**(ii) Chain bound.** Take the defects `c_1, c_2, ...` backwards from `c_1`. Let `H_i` be the depth of the walk below its maximum, with `w_l = 1 - mu^(-t)` and `S = sum_l e^(-H_l) w_l <= kappa`. The following identity holds exactly:

```text
Sigma_(c_i) = e^(H_i) [ sum_{l<=i} e^(-H_l) w_l + e^delta sum_{l>i} e^(-H_l) w_l ].
```

If size fails at every cut, then for every `i`:

- `(r_(c_i) + 1) ln A <= ln(j S) + Lam + H_i`;
- `H_(i+1) <= H_i + r_(c_i) ln lambda - (ln mu - ln lambda)`.

Summing the runs gives `sum r_(c_i) = p - k`.

A greedy recursion dominates every admissible sequence. So the word is excluded as soon as `p - k` exceeds the recursion total `Z*` (which has a closed form). Every bound is monotone in `T`, so `T = Tmax` is the worst case.

**(iii) Finite front and tail.**

- *Exact fronts.* The fronts cover rows 0, 1 for `p <= 33000` and row 2 for `p <= 25000`. They were computed in floating point with error `<= 1e-12`; every decision within `1e-7` of a boundary was redone exactly. The only failures with few defects are:
  - row 0: `(k,p) = (25,74), (45,148), (45,179)`;
  - row 1: `(63,284), (81,673), (84,568), (90,1062)`;
  - row 2: `(435,14835), (455,12932), (461,11029)`.
- *Rigorous tail* (`p` beyond the front).
- *Complete search at the obstructions.* The search used permissive float pruning, and every candidate was checked exactly:
  - row 0, `p = 74`, `T = 31`: `k <= 26` gives no candidates; `k = 27` gives 127 candidates, 109 of which fail every cut, none integral; `k = 28` gives 50,138 candidates, 46,827 of which fail every cut, none integral.
  - row 1, `p = 284`, `T = 119`: `k = 60..68` gives no candidates.

The bound 26 is sharp for the size method: at `p = 74` some 27-defect words fail at every cut. Those words are still nonintegral.

Asymptotically, every word with `k <= (1 - o(1)) ln p / ln(1 + theta_1)` defects is excluded (`theta_1 = ln lambda / ln A`). This is about `19.9 ln p` for rows 0, 1 and `40.1 ln p` for row 2.

## 3. Limits

- The size method fails for Sturmian words at `T = Tmax` when `{eta p}` is small. This happens for infinitely many `p` in every row; for row 0, e.g. `p = 74` and `p = 284`.
- Such words need the counting route of [B_mixed_rows.md](B_mixed_rows.md).
