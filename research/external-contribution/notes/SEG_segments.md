# Segments: an m-cycle theorem for the three fixed-bridge rows

**Status.** The closed form, Lemma DIV, the depth lemma, Theorem SEG, the unconditional tables and the unconditional closure of `m <= 5` are proved and were independently re-derived and re-computed by verifier run VS3, which also found one gap (closed by Lemma 0 below) and three corrections to Theorem SEG-B (applied). All numerical constants are rigorous interval computations (`mpmath.iv`) or exact integer computations. Inputs: Theorem G(a) of [L_log_gap.md](L_log_gap.md) for `p < 10^150509` and the repository's Laurent specialisation beyond; Theorem SEG-B also uses determinism C1 of [B_mixed_rows.md](B_mixed_rows.md). The corollaries in section 5 additionally use MIX(ii) of [B_mixed_rows.md](B_mixed_rows.md) and **inherit its status** (proved; the record computation is author-only and floating-point [F]); they were recomputed for this note and not re-checked by a second person. The sharpness example is a floating-point construction re-verified in interval arithmetic. The method is the A11 analogue of Steiner's 1-cycle theorem and the Simons-de Weger m-cycle theorem (section 7).

## 0. Setting

Words are cyclic words over the letters `x = (f, t)`, row `f in {0, 1, 2}`, `t >= 0`, of [B_mixed_rows.md](B_mixed_rows.md):

```text
b_x y' = A_x y + J_x,    A_x = 3^(q_f + t), b_x = 2^(d_f + t), J_x = 2^t J_f,   (q, d, J) = (3,5,7), (3,5,6), (8,13,2016).
```

- `h_x = b_x - A_x` (positive iff `t = 0`), `xi_x = J_x/h_x` (the fixed point of the letter map), gain `g_x = ln(b_x/A_x) = g(f,0) - t ln(3/2)`.
- Letters with `t = 0` are **rising** (`g > 0`), letters with `t >= 1` are **falling**.
- `g01 = g(0,0) = g(1,0) = 0.1698990`, `g2 = g(2,0) = 0.2220150`; the falling letter of smallest `|g|` is `(2,1)` with `|g21| = 0.1834501` (`|g(0,1)| = 0.2355661`).
- A **segment** is a maximal cyclic run of one letter. A word with `m` segments is written `(x_i, r_i)`, `i mod m`, `x_i != x_(i+1)`. `y_i` is the value at the start of segment `i`, `u_i = y_i - xi_i`, `v_i = h_i y_i - J_i = h_i u_i`.
- Walk at segment boundaries: `phi_0 = 0`, `phi_(i+1) = phi_i + r_i g_i`, `phi_(i+m) = phi_i + delta`, `delta = D ln2 - Q ln3 > 0` for a positive cycle, `Delta = 2^D - 3^Q`.
- `Lambda = -ln(1 - e^-delta)`.

**Values of `xi`.** `xi(0,0) = 7/5`, `xi(1,0) = 6/5`, `xi(2,0) = 2016/1631 = 288/233`; `xi(0,1) = -14/17`, `xi(1,1) = -12/17`, `xi(2,1) = -4032/3299`; for `t >= 2`, `0 < |xi| < 1` and `|xi|` decreases in `t` (the ratio of consecutive values reduces to `2 < 3`; checked exactly for `t <= 200`). No `xi_x` is an integer. `Dmax := max xi - min xi = 7/5 + 4032/3299 = 43253/16495 = 2.6221885`.

## 1. Closed form and divisibility (proved; VS3)

```text
LEMMA 1.1 (m-term closed form).  Inside a segment, y_(i+1) - xi_i = e^(-r_i g_i) u_i, hence
        u_(i+1) = e^(-r_i g_i) u_i + Delta_i,     Delta_i := xi_i - xi_(i+1),
        u_c e^(phi_c) (e^delta - 1) = sum_{l=c}^{c+m-1} Delta_l e^(phi_(l+1)),                       (1.1)
        (y_c - xi_c) Delta = sum_{l=c}^{c+m-1} (xi_l - xi_(l+1)) 2^(D(c..l)) 3^(Q(l+1..c+m-1)).
```

*Proof.* `b(h y' - J) = h(A y + J) - bJ = A(h y - J)` since `h = b - A`; iterate `r` times, multiply by `e^(phi_(i+1))` and telescope over one period. Multiplying (1.1) by `3^Q e^(-phi_c)` gives the last form. It holds for either sign of `Delta` and needs no condition on consecutive letters. QED

This is the analogue of the Steiner / Simons-de Weger cycle formula: `m` terms, not `p`. `J` enters exactly through the `xi`'s. Checked with exact rationals at every cut of 600 random words (`vs3_identities.py`).

```text
LEMMA DIV (segment divisibility).  If all cycle values are integers, then for every segment i:
        v_i != 0  and  b_i^(r_i) | v_i,   hence  |u_i| >= b_i^(r_i)/|h_i|.
```

*Proof.* `b^r v_end = A^r v_i` with integers `v_end, v_i` and `gcd(A, b) = 1`. `v_i = 0` would mean `y_i = xi_(x_i)`, which is not an integer. QED

This is where `J` is used exactly: for a scaled system `J'` with an integral fixed point the lemma fails. Checked on 750 genuine integral cycles of scaled systems `J' = kJ` (`v != 0` and `b^r | v` at every segment).

```text
LEMMA 0 (all-rising words).  An integral cycle has at least one falling segment (n- >= 1).
```

*Proof.* If every letter has `t = 0`, each letter map `y -> xi_x + (A/b)(y - xi_x)` is a contraction towards `xi_x in I = [6/5, 7/5]` with a convex combination, so it maps `I` into `I`. The cycle value is the fixed point of the composition, hence lies in `I`, which contains no integer. QED

(VS3 found that the source report's tables maximise only over `n- >= 1` while its theorem allows `n- = 0`; Lemma 0 closes this gap. Without it the all-rising bound is about 1% larger, and `P*(m)` for `m = 2..5` would be `14, 23, 31, 41`.)

## 2. The depth lemma (proved; VS3)

Let `c` be a boundary with `phi_c = max` over the window `(c - m, c]`, and `D_i = phi_c - phi_i >= 0` for `i` in that window.

```text
LEMMA 2.1.  |u_i| <= S e^(D_i)/(1 - e^-delta),   S := sum_l |Delta_l| <= Dmax m.
COROLLARY 2.2 (run bound).  For an integral word and every segment i in (c - m, c]:
        r_i ln b_i <= ln|h_i| + C + D_i,     C := ln S + Lambda <= ln(Dmax m) + Lambda.
```

*Proof.* From (1.1), `|u_i| (e^delta - 1) <= S e^(M_i - phi_i)` with `M_i = max_{l in (i, i+m]} phi_l <= phi_c + delta` (for `l > c` use `phi_l = phi_(l-m) + delta`). The corollary is Lemma DIV plus Lemma 2.1. QED

Checked with exact rationals at all boundaries of random positive words, and on 750 integral cycles of scaled systems.

## 3. Theorem SEG (proved; VS3)

```text
THEOREM SEG.  Let w be an integral cyclic word with m >= 2 segments: n01+ rising segments of rows 0/1,
n2+ rising segments (2,0), n- >= 1 falling segments.  Let C >= ln S + Lambda, C* := max(C + ln 5, 5.85),
   theta01 = g01/ln 32 = 0.0490225,  w01 = -ln(1 - theta01) = 0.0502649   (1/w01 = 19.8946081),
   theta2' = (g2/ln 8192)(1 + ln(1631/5)/C*),  w2 = -ln(1 - theta2')   (w2 < w01 whenever C* >= 5.85),
   W := n01+ w01 + n2+ w2,   R := C* (e^W - 1).
Then
   p <= R/g01 + min{ R/|g21|,  n- (log2 3 + (C + R)/ln 64) }.                                     (3.1)
```

*Proof.* Put `E_i = C* + D_i` for boundaries in the window.

1. A rising rows-0/1 segment has `r ln 32 <= ln 5 + C + D_i <= E_i`, so its rise is `<= theta01 E_i`. A rising row-2 segment has `r ln 8192 <= ln 1631 + C + D_i`, so its rise is `<= theta2 (E_i + ln 326.2) <= theta2' E_i` (as `E_i >= C*`). In both cases `E_(i+1) >= e^(-w_i) E_i`.
2. A falling segment has `E_(i+1) >= E_i`.
3. Order the rising segments by distance to `c`. Walking forward to `c` gives `E_start(k) <= C* e^(W_k)`, `W_k = w_1 + ... + w_k`, so the rise of the `k`-th is `<= C*(e^(W_k) - e^(W_(k-1)))`. Telescoping, the total rise is `R_tot <= R`.
4. Every rising letter gains `>= g01`, so the rising letters number `<= R/g01`.
5. The total fall is `R_tot - delta < R` and every falling letter has `|g| >= |g21|`. Also, per falling segment, `ln|h_i| < ln A_i <= log2(3) ln b_i`, so `r_i < log2 3 + (C + D_i)/ln b_i` with `ln b_i >= ln 64` and `D_i <= R`. QED

**The function `F`.** For fixed `m` the right side of (3.1) is largest at `n2+ = 0` and increases in `m` and in `C`. Define `F(m, Lambda)` as its maximum over `n- in [1, m-1]` with `C = ln(Dmax m) + Lambda` (the tail `n- > 80` is bounded geometrically). Then **an integral word with `m` segments has `p <= F(m, Lambda)`.**

**Bounding `Lambda`.** `1 - e^-delta = 2 e^(-delta/2) sinh(delta/2) >= delta e^(-delta/2)`, so `Lambda <= ln(1/delta) + delta/2`, and `Lambda <= 0.9328` if `delta >= 1/2`. With `Q < (8 + eta_2) p < 8.5476 p` and Theorem G(a):

```text
Lambda <= ln(8.5476 p) + 14.074          (p <= 10^150509, so Q < 10^150510.9),
```

and beyond `10^150509` the repository's Laurent form `ln(1/delta) < 28 max{ln(4Q) + 0.38, 10}^2` (its side condition `D < 3Q` holds since `D <= 5Q/3`). Rhin is not used.

Heuristically `F ~ 6.13 (ln(mp) + 18.79) e^(w01 (m-1))`; the additive constant is `ln Dmax + ln 8.5476 + 14.074 + ln 5 = 18.7931` (the source report's `18.5` is corrected).

Checks (`vs3_identities.py`): (3.1) with the word's own `S`, actual `Lambda` and actual split holds on all 750 integral cycles of scaled systems (max `p/F = 0.485`). Those cycles are not excluded by anything: Theorem SEG is a size theorem, valid for every `J'` with the same `Dmax`, and it is not a closure.

## 4. Unconditional consequences (proved; VS3)

```text
COROLLARY SEG-1.  (i) An integral word with m segments has p <= P*(m):
   m    2   3   4   5   6   8   10   15   20   30    50      100        200          300            400                500
   P*  13  22  31  40  50  73   98  175  277  585  2003   29,722  5,355,910  930,979,686  158,934,733,686  26,783,361,863,616
 (ii) Equivalently, an integral word of length p has more than m0(p) segments:
   p     1e12  1e13  1e15  1e20  1e30  1e50  1e100  1e1000  1e10000  1e150509
   m0     435   480   570   796  1248  2156   4435   45619   457855   6894382
   m0(p)/ln p = 15.74 (p = 1e12) -> 19.8938 (p = 1e150509) -> 1/w01 = 19.8946.
```

*Proof.* `F(m, .)` depends on `p` only through `Lambda`, affinely, with slope `s(m)`; so `p - F` increases once `p > s(m)`, and `s(m) < P*(m)` in every listed case. Up to `10^150509` use the Theorem G(a) bound; beyond, at `p = 10^150509` the Laurent form gives `Lambda <= 3.363e12` and `F(500) <= 1.63e24`, and `F` grows only like `(ln p)^2` (`dF/dp < 10^-150489`). QED

```text
THEOREM SEG-5 (unconditional, every p).  No integral word over the three rows has m <= 5 segments.
```

*Proof.* For `p > P*(m)` by Corollary SEG-1. For `p <= P*(m)` (13, 22, 31, 40): with the word's **actual** `delta` (interval arithmetic, exact sign of `2^D - 3^Q`), list all admissible `(p, D, Q)`; the composition is then forced (`n2 = (D - Q - 2p)/3`, `n01 = p - n2`, `T = Q - 3 n01 - 8 n2`); enumerate every cyclic `m`-segment word with that composition and test integrality with integers only. `T = 0` triples were filtered with the larger all-rising bound, so this step does not rely on Lemma 0.

| `m` | admissible triples | max `p` | words | integral |
|---|---|---|---|---|
| 2 | 15 | 4 | 42 | 0 |
| 3 | 61 | 7 | 1,692 | 0 |
| 4 | 142 | 11 | 45,046 | 0 |
| 5 | 256 | 14 | 1,641,990 | 0 |

In total 1,688,770 words, none integral (`vs3_smallm.py`, about 30 s; the triple counts include `p = 1` triples, which carry no word with `m >= 2`). QED

A non-primitive word reduces to its primitive root, which has no more segments (a power `u^k` with `m_u >= 2` has `k m_u` segments; `m_u = 1` is a fixed point, not an integer).

## 5. Corollaries using MIX(ii) (status inherited from MIX(ii))

MIX(ii) of [B_mixed_rows.md](B_mixed_rows.md) says that every word over the three rows with `p <= 22291` is nonintegral (proved; record computation author-only [F]). So every integral word, and its primitive root, has `p >= 22292`.

```text
COROLLARY SEG-M.  (i) No integral word over the three rows has m <= 94 segments.
 (ii) No integral word whose segments alternate between a (2,0)-run and a falling segment
      (n01+ = 0, n2+ = n- = n) has n <= 139, i.e. at most 278 segments.
```

*Proof.* (i) `F(94, Lambda(22292)) <= 21,704.72 < 22292` (and `F(95, .) = 22,840.89 > 22292`, so 94 is the limit at this starting point); the slope `s(94) = 1203.9 < 22292`, so `p - F(94, Lambda(p))` increases for `p >= 22292`; beyond `10^150509` as in Corollary SEG-1. (Equivalently `P*(94) = 21687 <= 22291`.) The all-rising bound is also below `22292` up to `m = 94`, so (i) does not even need Lemma 0. (ii) (3.1) with `n01+ = 0` at `p = 22292`: `F <= 22,219.67 < 22292` at `n = 139` and `F = 22,891.54 > 22292` at `n = 140`; slope `<= 656.6`; `w2` decreases in `C*`, so evaluating it at `p = 22292` is the worst case. QED

## 6. Theorem SEG-B: powers of blocks (proved with corrections; VS3)

Let `w = v_1^(r_1) ... v_m^(r_m)` (cyclic) with blocks `|v_i| <= ell` letters, `w` primitive and not a power of any `v_i`. Block maps `b_v y' = A_v y + J_v`, `h_v = b_v - A_v != 0`, `xi_v = J_v/h_v`.

```text
THEOREM SEG-B.  For an integral such word,
   p <= m [ 1.585 ell + (C_B + C_B' (e^((m-1) w01) - 1 + theta01))/ln 32 ],
   C_B = ln(2 Xi_ell m) + Lambda,   C_B' = C_B + 7.18 ell,
   ln Xi_ell = 0.222 ell + ln(0.4878 ell (8.5476 ell + 2.5)) + 13.824     (|xi_v| <= Xi_ell, ell <= 14763).
```

*Proof.* Lemmas 1.1 and DIV hold verbatim for any affine block map. Nonvanishing: `y_i = xi_(v_i)` would, by determinism C1 of [B_mixed_rows.md](B_mixed_rows.md), make the orbit `v_i`-periodic, so `w` would be a power of `v_i`. Lemma 2.1 holds with `|Delta_l| <= 2 Xi_ell`. Run bound: `r ln b_v <= ln|h_v| + C_B + D_i` with `ln|h_v| <= log2(3) D_v ln 2`; for a rising block the rise is `<= 1.585 g_v + theta_v (C_B + D_i) <= theta01 (C_B + 7.18 ell + D_i)` (`theta_v <= theta01` since `Q_v/D_v >= 3/5`). Then steps 1-3 of Theorem SEG give the bound on the total rise, and the letters per segment are `<= 1.585 ell + (C_B + D_i)/(5 ln 2)`. For `Xi_ell`: `J_v/A_v <= 0.3073 ell e^(g2 (ell - 1))`, `|e^(g_v) - 1| >= 0.63 min(|g_v|, 1)`, and if `|g_v| < 1` then `T_v < 0.5476 ell + 2.47`, `Q_v < 8.5476 ell + 2.5`, and Theorem G(a) gives `|g_v| > e^(-13.824)/Q_v`. QED

**Corrections (VS3).**
1. If **every** block rises, the block starting at the window top contributes `theta01 C_B'`: the term `+ theta01` above. The source report omitted it; no table value changes.
2. `g2 = 0.2220150 > 0.222`. The step `e^(g2 (ell - 1)) <= e^(0.222 ell)` holds only for `ell <= g2/(g2 - 0.222) = 14763.67` (the verification report gave 14801; the recomputed limit is 14763). This covers every table entry (`ell <= 10^4`).
3. Nonvanishing of `v_i` needs determinism C1 (section 1 of [B_mixed_rows.md](B_mixed_rows.md)), because `xi_v` can be an integer for a block. This is an input of the theorem.

**Numbers** (largest `m` excluded; rigorous intervals; `vs3_constants.py`):

| `ell` | 1 | 2 | 5 | 10 | 20 | 50 | 100 | 1000 | `10^4` |
|---|---|---|---|---|---|---|---|---|---|
| all `p >= 10^20` (unconditional) | 720 | 719 | 715 | 709 | 702 | 689 | 678 | 635 | 591 |
| all `p` (via MIX(ii), status inherited) | 63 | 60 | 56 | 50 | 44 | 34 | 27 | 8 | none |

In each case the slope in `Lambda` is below the starting `p`, so the exclusion persists for all larger `p` up to `10^150509`; beyond, the Laurent form gives a bound `<= 3.5e30` even for `m = 720`, `ell = 10^4`. For `ell = 1` SEG-B is weaker than Theorem SEG only because its constants are cruder.

## 7. Sharpness, scaling and the wall

**Size phantoms (computed; re-verified in interval arithmetic by VS3).** One falling letter `(0, T)` with `T` the largest value with `delta > 0`, followed by `n` rising segments alternating `(1,0)`, `(0,0)` with runs `max(1, floor(c a^(n-j)))`, `a = 1/(1 - 0.95 theta01)`, and `c` maximised by bisection (`vs3_phantom.py`):

| `m` | `p` | `T` | `delta` | min over segments of `ln abs(h_i u_i) - r_i ln b_i` | `F(m)` (actual `Lambda`) | `p/F` |
|---|---|---|---|---|---|---|
| 41 | 41 | 17 | 0.0729537 | 1.1573797 | 357.6 | 0.115 |
| 521 | 1,908,151,184,689 | 799,558,437,596 | 5.4539171e-4 | 2.3912253 | 2.2491e13 | 0.0848 |

(`m = 521`: `D = 10,340,314,361,041`, `Q = 6,524,011,991,663`, `c = 1.582344`, `Lambda = 7.5143`.) These words pass **every** per-segment size test `|v_i| >= b_i^(r_i)`.

*Caveat (VS3).* A phantom is not integral and fails the actual congruences. It shows only that arguments using the **size** consequence of per-segment divisibility together with the gap identity cannot exclude more than about `ln p / w01` segments. It says nothing about arguments that use the congruences themselves.

**Scaling.** `m0(p) = (ln p - ln ln p - O(1))/w01`: about `19.9 ln p` segments are excluded, unconditional. The Diophantine input enters `F` linearly, hence only as `ln ln p` in `m0`; the `J`-data (`Dmax`, `h`) enter as additive constants; the exponent `w01` depends only on the row data `(q, d)`. Typical words have `rho p` segments (`rho ~ 0.02-0.1`), so the gap is exponential. The excluded class has at most `(3 eta_2 p)^m C(p, m) = e^(O(ln^2 p))` words: it has dimension 0.

**The wall.** A `k`-segment height lemma `ln|v_i| >= (1 - eps) sum_{j<k} r_(i+j) ln b_(i+j) - k c1` would multiply `m0` by about `k(1 - eps)`; closing typical words would need `k ~ rho p/(20 ln p)`, i.e. an essentially global statement. As a statement about all admissible forward classes it is false (pigeonhole), so it would have to be two-sided and use that `y_i` is a value of this cycle: a pointwise avoidance statement of the same Erdős-ternary type as ML2 in [R2_band_row2.md](R2_band_row2.md) and Theorem EQ in [B_mixed_rows.md](B_mixed_rows.md). Two-segment congruences reduce to 3-term `{2,3}`-unit equations with unknown coefficients, for which Baker-type bounds give only `ln ln` growth. Open.

**Literature.** The closed form and the structure of Theorem SEG follow R. P. Steiner, *A theorem on the Syracuse problem*, Proc. 7th Manitoba Conf. on Numerical Mathematics (1977), 553-559 (1-cycles), and J. Simons and B. de Weger, *Theoretical and computational bounds for m-cycles of the 3n+1 problem*, Acta Arith. 117 (2005), 51-70 (m-cycles). For the Collatz map itself the m-cycle bounds are `m <= 68` (Simons-de Weger) and `m <= 91` (C. Hercher, J. Integer Seq. 26 (2023), Art. 23.3.5); they live in the same logarithmic regime. Our segments are runs of one A11 letter, not the m-cycles of those papers, so the numbers are not comparable. We used these papers as templates only and did not re-check their results.

## 8. Scripts

| script | content |
|---|---|
| `vs3_lib.py`, `vs3_F.py` | exact letter maps, cycle values, closed form; rigorous `F(m, C)`, slopes, `Lambda` via Theorem G(a) / Laurent (modules) |
| `vs3_constants.py` | constants, `m0(p)`, `P*(m)`, Lemma-0 effect, Laurent tails, Corollary SEG-M, SEG-B table |
| `vs3_identities.py` | closed form, depth lemma, `xi` facts, Lemma DIV, Corollary 2.2 and (3.1) on genuine cycles of scaled systems, fixed-point systems, Lemma 0 |
| `vs3_smallm.py` | Theorem SEG-5 (exhaustive, `m <= 5`) |
| `vs3_phantom.py` | the size phantoms |

Commands are in [../README.md](../README.md), section 6.
