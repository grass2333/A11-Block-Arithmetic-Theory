# Pure row 2: normal form, a counting identity, and an all-p closure of the band class

**Status.** Sections 1-4 and the lift lemma are proved; the proofs and all constants were re-derived and re-computed independently by verifier run VB1. VB1 also found and repaired an error in the tail of Theorem BO-ALL (section 5.3); the repaired version is the one stated here. Theorem BO-G uses only Theorem G(a) of [L_log_gap.md](L_log_gap.md). Theorem BO-ALL uses Theorem G(a) and, for `p >= 10^150509` only, Rhin's bound (Theorem G(b), a literature input known to us only through a secondary quotation). The case split of BO-ALL below `p = 111`, Lemma SW2 / Lemma SW-10 in section 6, and the small constant repairs in sections 2 and 4 (`1/delta + 1`; the sharp Theorem G(a) constant) were written for this note; they are checked by the scripts listed but were **not** re-checked by a second person. Band entropy values are floating-point numerics and are used in no proof. Pure row 2 itself is **not** closed: section 7 states the missing lemma.

## 0. Setting

A pure row-2 word is a cyclic word of `p` letters `(2, t_i)`, `t_i >= 0`, each the block

```text
2^(13 + t) y' = 3^(8 + t) y + 2^t * 2016          (A11 block 1^(6+t) 2 5).
```

Notation (as in [B_mixed_rows.md](B_mixed_rows.md)):

- `L = ln(3/2)`, `g0 = 13 ln2 - 8 ln3 = 0.22201503793`, `eta_2 = g0/L = 0.5475564567572739`, `omega = 2016/2^13 = 63/256`.
- `T = sum t_i`, `T_j = t_0 + ... + t_(j-1)`, `Q = 8p + T`, `D = 13p + T`, `delta = D ln2 - Q ln3 = (eta_2 p - T) L`, `Tmax = floor(eta_2 p)`. A positive cycle needs `delta > 0`, i.e. `T <= Tmax`.
- Discrepancy: `d_j = jT/p - T_j` (p-periodic), `Dsc(w) = max_j d_j - min_j d_j`. Dsc is invariant under rotation, and a non-primitive word has the same Dsc as its primitive root.
- The drift-corrected walk of [B_mixed_rows.md](B_mixed_rows.md) is exactly `phi~_x = L d_x` for pure row 2, so its oscillation is `L Dsc`.

## 1. Normal form and the mod-7 dichotomy (proved; VB1)

```text
LEMMA NF.  In an integral pure row-2 cycle,  y_i = 9 * 2^(t_i + 5) * x_i  with x_i odd, 3 not dividing x_i, and
        2^(13 + t_(i+1)) x_(i+1) = 3^(8 + t_i) x_i + 7         (indices mod p).
```

*Proof.* `2016 = 2^5 * 63`. In `2^(13+t) y' = 3^(8+t) y + 2^(t+5) 63` the left side has 2-adic valuation `>= 13 + t > t + 5`, so `v2(y) = t + 5` (this is C1 of [B_mixed_rows.md](B_mixed_rows.md); `t` is the increment of the letter leaving `y`). With `y = 2^(t+5) u`, `u` odd, the equation becomes `2^8 y' = 3^(8+t) u + 63`, so `9 | y'`. Every `y_i` is some `y'`, so `y_i = 9 * 2^(t_i+5) x_i`, and substituting gives the displayed recursion. Its right side is `== 1 (mod 3)`. QED

```text
LEMMA M7.  Mod 7 the recursion of Lemma NF is homogeneous.  Hence either 7 divides every x_i, or 7 | Delta,
and  7 | Delta  <=>  2D - Q == 0 (mod 6)  <=>  6 | T.   So: if 6 does not divide T, then 63 | y_i for all i,
and x_i = 7 z_i is a cycle of the reduced system 2^(13 + t') z' = 3^(8 + t) z + 1  (J = 288).
```

*Proof.* If no `x_i` is divisible by 7, the product around the cycle gives `2^D == 3^Q (mod 7)`. Since `2 == 3^2` and 3 has order 6 mod 7, this is `2D - Q == 0 (mod 6)`, and `2D - Q = 18p + T`. QED

The "or" is inclusive. Neither branch closes anything by itself; the J = 288 branch has no homogeneous prime. Lemmas NF and M7 were checked exactly on 200 genuine cycles of scaled systems `J' = 2016 m` (`m` minimal, prime to 6), where the normal form reads `2^(13+t') x' = 3^(8+t) x + 7m` (`vb1_sanity.py`): 0 failures.

## 2. Theorem CX: a counting identity at every element (proved; VB1)

```text
THEOREM CX.  Let w be an integral pure row-2 word.
 (a) Every value satisfies
        y_x <= M* := omega p e^(L Dsc) / (1 - e^(-delta))  <=  omega p e^(L Dsc) (1/delta + 1).
 (b) If w is primitive, n is such that 3^n > max y, and every window u of l consecutive letters has
     Q_u >= n, then  p <= #{distinct length-l cyclic factors of w} <= #{classes mod 3^n reachable by
     backward row-2 words}.
```

*Proof.* (a) `y_(x+1) = lambda_x y_x + omega` with `lambda_x = 3^(8+t_x)/2^(13+t_x) = e^-(g0 - t_x L)`, and `omega` does not depend on `t`. Unrolling once around the cycle,

```text
y_x = omega/(1 - e^-delta) * sum_{k=0}^{p-1} e^(phi_(x-k) - phi_x),     phi_j = L d_j + j delta/p,
```

and `phi_(x-k) - phi_x = L(d_(x-k) - d_x) - k delta/p <= L Dsc`. The second inequality is `1/(1 - e^-x) <= 1/x + 1` for `x > 0`, which is `(1 + x) e^-x <= 1`. Primitivity is not needed, and the bound is sharp at `p = 1`.

(b) For the window `u` of `l` letters ending at `x`, `2^(D_u) y_x = 3^(Q_u) y_(x-l) + J_u`, so `y_x == J_u 2^(-D_u) (mod 3^(Q_u))` with `Q_u >= n`. The `p` values are distinct (C1: `y` determines its letter, so a repeated value would give a shorter period) and lie in `[1, 3^n)`, so distinct values have distinct windows and distinct classes. QED

*Remark (correction of a constant).* The source report replaced `1/(1 - e^-delta)` by `1/delta`, and its verification proposed `1/delta + 1/2`. Both are slightly too small: `1/(1 - e^-x) = 1/x + 1/2 + x/12 - ...`. The bound `1/delta + 1` used here is valid for every `delta > 0`; it changes no constant below (section 4).

Checks (`vb1_sanity.py`): the identity in (a) holds to relative error `< 1e-57` on 404 genuine cycles of scaled systems; the bound is never violated (worst ratio `y/M* = 1`, at `p = 1`); windows are distinct on all primitive test cycles.

## 3. The Kraft count of reachable 3-adic classes (proved; VB1)

`y_x mod 3^m` is determined by the last letter `t` and `y_(x-1) mod 3^(m-8-t)`. When `8 + t >= m` the residue is `2016 * 2^-13 mod 3^m`, the same for every such `t` (merged leaf). Hence the number of reachable classes is at most `N(m)`, where

```text
N(m) = 1  (m <= 8),     N(m) = 1 + sum_{k=1}^{m-8} N(k)  (m >= 9).
```

Exact residue sets satisfy `|R(m)| <= N(m)` for `m <= 34` (e.g. `|R(34)| = 281 <= N(34) = 423`).

*Exponent.* If `r > 1` and `r^8 - r^7 >= 1`, then `N(m) <= r^(m-1)` by induction: `N(m) <= 1 + (r^(m-8) - 1)/(r - 1) <= r^(m-1)`, using `r^7 (r - 1) >= 1` and `r - 1 < 1`. The rational `r = 246411/200000 = 1.232055` is admissible (exact check), so with `s = log_3 r <= 0.189951913995977`:

```text
p <= N(n) <= r^(n-1) <= (M*)^s       for n = floor(log_3 M*) + 1.
```

(The root of `r^8 = r^7 + 1` is `r* = 1.2320546314`, `s* = 0.1899516417`.)

## 4. Theorem BO-G (proved; VB1)

```text
THEOREM BO-G.  Every integral pure row-2 cycle (any increments t_i >= 0) whose primitive period p
satisfies p < 10^150509 has
        Dsc(w) > 8.0512236 ln p - 35.928129        (oscillation L Dsc > 3.264490 ln p - 14.567603).
Values of the right side: 186.535 at p = 1e12, 334.844 at 1e20, 1817.93 at 1e100, 2,790,194.35 at 10^150509.
```

*Proof.* Apply section 3 to the primitive root. `Q = 8p + T < (8 + eta_2) p < 10^150510.9`, so Theorem G(a) applies to `delta = |D ln2 - Q ln3|` for every `T`. Its sharp constant `ln(698813 + 2) - ln ln2 = 13.82365424` ([L_log_gap.md](L_log_gap.md), section 2) gives `1/delta < e^13.82365424 Q`, and since `Q >= 8`,

```text
1/delta + 1 < e^13.82365424 Q + 1 <= e^13.8237 Q,    as  Q (e^13.8237 - e^13.82365424) >= 369 > 1.
```

So `M* < omega e^(L Dsc) e^13.8237 (8 + eta_2) p^2`, and `p <= M*^s` gives `L Dsc > (1/s - 2) ln p - ln(omega (8 + eta_2)) - 13.8237`, i.e. `Dsc > 8.05122361685 ln p - 35.9273891592`, which implies the stated form. QED

*Remarks.*
- With the rounded constant 13.824 the additive constant would be `35.9281290502`, slightly larger than the stated `35.928129`; the stated form is valid because of the sharp constant above.
- The source report's looser form `Dsc > 8.0506709 ln p - 57.604219` (Kraft bound `3^(s(n+7))`, `s = 0.18996`) is also valid.
- `p` is the **primitive** period. For a non-primitive cycle only the bound for `p/k` follows.
- CNT-a of [B_mixed_rows.md](B_mixed_rows.md) gives `28.1529 ln p - 62.72` for **0/1** row-2 words; BO-G is the version for arbitrary increments.

## 5. The lift lemma and Theorem BO-ALL

### 5.1 Lift lemma (proved; VB1)

Let `u_j = d_j - min d` (so `0 <= u_j <= Dsc`), `alpha = T/p`. Then `u_(j+1) = u_j + alpha - t_j`, so `u_j mod 1 = u_0 + j alpha mod 1` is a rotation orbit, independent of the word, and the word is determined by the positions `u_j`.

```text
LIFT LEMMA.  Let 1 <= W < 2, beta = W - 1.
 (i)   A residue r in [0,1) has two lifts r, r + 1 in [0, W] iff r <= beta, otherwise one.
 (ii)  Normalising each window of l letters by its own minimum, the start is u'_0 == -k alpha (mod 1) for
       some k <= l, so there are at most 2(l + 1) starts; a window is determined by its start and its lifts.
 (iii) (Grid lemma.)  If a/q is a fraction with q^2 |alpha - a/q| <= 1, any q consecutive rotation points
       are the points of a shifted 1/q-grid, moved by perturbations of one sign and size < 1/q.  The points in
       [0, beta] then come from grid points in a half-open interval of length beta + 1/q, so at most
       K := ceil(beta q) + 1  (<= floor(beta q) + 2)  of them.  The last r = l mod q points sit on r distinct
       grid points, so
             N(l) := #{j < l : (u_0 + j alpha) mod 1 <= beta}  <=  floor(l/q) K + min(l mod q, K).
 (iv)  Hence  #{band windows of l letters with Dsc <= W}  <=  2 (l + 1) 2^(N(l)).
```

The constraint `t_j >= 0` only removes branches. For `T = Tmax` one has `|alpha - eta_2| = delta/(pL) < 1/p`, and the convergent `829/1514` of `eta_2` has `1514^2 |eta_2 - 829/1514| = 0.719953`, so the grid hypothesis holds for `alpha` at every `p >= 10^150509`.

Checks (`vb1_lift.py`): exact enumeration of all words of length 8-16 with oscillation `<= W` for 4 slopes and `W in {1.5, 1.9, 1.945}` (36 cases), 300 random grid-lemma instances, and random cyclic band words of length 999-3001: 0 violations.

### 5.2 Theorem BO-ALL

```text
THEOREM BO-ALL.  Let W* = 1 + 1433/1514 = 2947/1514 = 1.9464993.  Every pure row-2 word (any increments,
any p, any rotation, primitive or not) with Dsc(w) <= W* is nonintegral.  In particular this holds for
Dsc <= 1.945.
Dependencies: Theorem G(a) for p < 10^150509; Rhin's bound (Theorem G(b), literature, secondary quotation)
for p >= 10^150509.  No other input.
```

*Proof.* Pass to the primitive root (same Dsc, smaller `p`). Let `p` be its period.

1. **`p = 1`.** `Tmax = floor(eta_2) = 0`, so the only candidate is `t = 0`, with fixed point `y = 2016/1631 = 288/233`, not an integer.
2. **`p >= 2`, `T <= Tmax - 1`.** Then `delta >= L` and `1/(1 - e^-delta) <= 3`, so `M* <= c p` with `c = 3 omega e^(L W*) = 1.6254865`. Section 3 gives `p <= (c p)^s`, false for `p > 1.1206615`. (Exact check of `p > N(n)` for `p = 2..4999` as well.) This case is also contained in MIX-TOP of [B_mixed_rows.md](B_mixed_rows.md).
3. **`T = Tmax`, `2 <= p <= 110`.** With the exact `delta(p, Tmax)`, `n = floor(log_3 M*) + 1` and the exact `N(n)`: `p > N(n)` for every such `p` (worst ratio `N(n)/p = 0.5` at `p = 2`, where `T = 1`, `delta = 0.038565`, `n = 4`, `N(4) = 1`).
4. **`111 <= p < 10^150509`.** Theorem BO-G gives `Dsc > 8.0512236 ln p - 35.928129`, which exceeds `W*` for `p > 110.41078` (at `p = 111` it is `1.98935`).
5. **`p >= 10^150509`, `T = Tmax`.** (`T <= Tmax - 1` is case 2.) Rhin gives `ln(1/delta) < 13.3 ln Q + 6.1256`; with `R = e^6.1256 Q^13.3`, `1/(1 - e^-delta) <= 1/delta + 1 < R + 1` and `ln(R + 1) - ln R < 1/R` is negligible. So `ln M* <= 14.3 ln p + C(W)` with `Q < (8 + eta_2) p`. Take `n = floor(log_3 M*) + 1` and `l = ceil((n + W)/(8 + alpha))`; then every window of `l` letters has `Q_u = 8l + (sum of its t) >= 8l + l alpha - W >= n` (the window sum of `t` is at least `l alpha - Dsc`). Theorem CX(b) and the lift lemma give
   ```text
   p <= 2 (l + 1) 2^(floor(l/q) K + min(l mod q, K)),     q = 1514, K = ceil((W - 1) q) + 1.
   ```
   An exact scan over **every** step value of `l` from `p = 10^150509` up to the point where a smooth convex bound with positive derivative takes over (`vb1_bo.py`, `vb1_join.py`) shows this inequality fails for all `p >= 10^150509`: minimum margin 46.07 bits at `W = W*` (`K = 1434`) and 742.07 bits at `W = 1.945` (`K = 1432`).

The ranges join without a gap (`vb1_join.py`). As an independent cross-check, all 35,401 pure row-2 words with `p <= 12` and `T <= Tmax` were tested for integrality with integers only: none is integral. QED

Small `p` are also covered by MIX(ii) of [B_mixed_rows.md](B_mixed_rows.md) (`p <= 22291`); the proof above does not need it.

### 5.3 Correction of the tail (found by VB1)

The source report bounded the last block by `ceil(l/q) K` and checked the final inequality at only five values of `p`, arguing that the margin increases. That is false: the bound jumps by `K ~ 1432` bits whenever `l` crosses a multiple of `q`.

- With the `ceil` count, `W = 1.9451783`, `q = 1514`: the inequality **fails**, first at `log10 p ~ 150689.44`, for 93,323 values of `l`, worst deficit 640.53 bits. The correct threshold for that count is `W = 1.9438573`.
- The slope ratio at `W = 1.9451783` is `0.998372` (computed with `K/q`), not `0.9975` (computed with `beta`).
- The remainder-exact count of the grid lemma (iii) repairs the proof and raises the threshold to `W* = 1 + 1433/1514`. For `K = 1435` the asymptotic rate `K/q * 14.3 ln2/(ln3 (8 + eta_2)) = 1.000463` exceeds 1; for `K = 1434` it is `0.999766`.
- Other convergents (remainder-exact count): `q = 347: 1.9423631`, `389: 1.9434447`, `1903: 1.9464004`, `14835: 1.9458038`, `16738: 1.9456327`, `31573: 1.9441928`, `79884: 1.9390742`, `111457: 1.9350153`. The asymptotic ceiling of the method is `W < 1 + (8 + eta_2) ln3/(14.3 ln2) = 1.947382`.
- Laurent's bound cannot replace Rhin here: the argument needs an irrationality measure linear in `ln Q` with exponent below `14.3`.

## 6. What the band class contains

The **band class** is the set of pure row-2 words with `Dsc <= W*`.

- **Christoffel (mechanical) words.** For a mechanical 0/1 word of slope `alpha` and intercept `rho`, `d_j = {j alpha + rho} - {rho}`, so `Dsc < 1`. (Proved; VB1.)
- **Bounded oscillation.** Every word whose drift-corrected walk has oscillation `<= 0.63` has `Dsc <= 0.63/L = 1.5538`. (Proved; VB1.)
- **Size (numerical).** The lift cocycle's Lyapunov exponent at `alpha = eta_2` (two starts, 150,000 steps, floating point; `vb1_lift.py`) gives the band entropy `h(W)` in bits per letter: `h(1.2) = 0.200`, `h(1.5) = 0.500`, `h(1.8) = 0.6952`, `h(1.945) = 0.780`, `h(2.0) = 0.8122`, `h(2.2) = 0.8854`. For `W <= 1.5` the value equals `beta`. These numbers are used in no proof. A rigorous exponential lower bound follows from Lemma SW-10.

```text
LEMMA SW-10 (proved here; vb1_swap.py (D)).  Let w be a mechanical 0/1 word with 1/2 < alpha = T/p < 2/3.
Its factors "10" are pairwise disjoint and there are exactly p - T of them.  Replacing any subset of them
by "01" gives a word with Dsc < 2 - alpha.
```

*Proof.* With `alpha > 1/2` there is no factor `00`, so every `0` is preceded by a `1`: `p - T` factors `10`, and two of them cannot overlap. A transposition at boundary `b` changes only `T_(b+1)`, hence only `d_(b+1)`, by `±1`. For a factor `10` at `b`, `x = {(b+1) alpha + rho}` satisfies `x < alpha` (since `t_b = 1`) and `x < 1 - alpha` (since `t_(b+1) = 0`); the swap raises `d_(b+1) = x - {rho}` by 1, to less than `2 - alpha - {rho}`. All other `d_j` lie in `[-{rho}, 1 - {rho})`. QED

So the band class contains at least `2^(p - Tmax) ~ 2^(0.4524 p)` words of each large period (words with linearly many swaps).

```text
LEMMA SW2 (proved here; vb1_swap.py (C): all 692,464 words for 5 <= p <= 40, 0 violations).
Every word obtained from a mechanical 0/1 word with 1/2 < alpha < 2/3 by at most two adjacent
transpositions has Dsc < 3 - 2 alpha.
```

*Proof.* Each transposition changes one `d_b` by `±1`. A swap `10 -> 01` at `b` raises a value `x - {rho}` with `x < 1 - alpha` (as above); a swap `01 -> 10` lowers a value `x' - {rho}` with `x' >= alpha` (since `t_b = 0`). Two raises at different boundaries give a range `< 2 - alpha`; one raise and one lower give `< (2 - alpha) - (alpha - 1) = 3 - 2 alpha`; two lowers give `< 2 - alpha` by symmetry. The overlapping cases `011 -> 101 -> 110` (two lowers at adjacent boundaries) and `110 -> 101 -> 011` (two raises) give `< 1 + alpha <= 3 - 2 alpha`. A transposition undone by the second one gives the original word. QED

Consequences.

- `3 - 2 alpha <= W*` iff `alpha >= (3 - W*)/2 = 0.526750`. For `T = Tmax` this holds for every `p` except `p in {2,...,10, 12, 14, 16, 18, 19, 20, 21, 23, 25, 27, 29, 31, 38, 40, 42}`; those 0/1 words are covered by Theorem B (row 2, `p < 1,305,911` [FLOAT]) and MIX(ii) of [B_mixed_rows.md](B_mixed_rows.md). Words with `T <= Tmax - 1` are covered for every `p` by case 2 of the proof of BO-ALL (it needs only `Dsc <= 3`) and by MIX-TOP.
- So every pure row-2 word within **two** adjacent transpositions of a mechanical word is nonintegral: by BO-ALL when `alpha >= 0.52675`, and by the results just cited otherwise.

**Not contained: three or more swaps (correction).** The source report claimed that the band class contains all words within `<= 19` swaps of a mechanical word. **This is false** (VB1). Exhaustive search gives a maximal `Dsc` of `1.9756` at transposition distance 3 (`p = 41`; `1.9825` at `p = 57`) and `2.3659` at distance 4. An explicit primitive example: `p = 100003`, `T = 54757 = Tmax`, the mechanical word with one swap near the maximum of `d` and two near its minimum has `Dsc = 200004/100003 = 1.99998 > W*` (transposition distance 3). The same construction at `p = 1000003` gives `2000004/1000003`. Words with 3 to 19 swaps remain covered only by the bounded-swap thresholds of [L_log_gap.md](L_log_gap.md), section 5 (which are unaffected: they are a different argument, valid above their thresholds).

## 7. Open: the missing lemma for pure row 2

After BO-G and BO-ALL, the open primitive pure row-2 words are those with `T = Tmax` and `Dsc > 8.0512 ln p - 35.93` (for `p < 10^150509`), resp. `Dsc > W*` (beyond). Typical words have `Dsc ~ c sqrt(p)`. Every closure must use `J` exactly (NOGO-2 of [B_mixed_rows.md](B_mixed_rows.md): replacing `J` by `J Delta_w` keeps all size and tree data and makes the word integral), and must be pointwise.

```text
MISSING LEMMA ML2 (open).  There are explicit c > 0 and N0 such that for every N >= N0: if an odd
integer x has
 (i)  a backward orbit x = x_0 <- x_(-1) <- ... under 3^(v-5) x + 7 = 2^(v') x' (all v >= 13) of 3-adic
      length N along which every suffix is contracting, and
 (ii) a forward orbit of 2-adic length N that stays in row 2 and never goes below x,
then x >= 3^(cN).   (Even "x -> infinity as N -> infinity" suffices: a cycle supplies (i), (ii) for every N,
with x its minimum.)
```

ML2 is the row-2 case of the statement "L3(N) -> infinity" of Theorem EQ in [B_mixed_rows.md](B_mixed_rows.md), sharpened by the two-sided condition. It is a pointwise avoidance statement of Erdős-ternary type; no known technique proves an effective instance of this type. Two weaker improvements would only enlarge the band class: a rigorous bound on `h(W)` combined with Theorem CX, and an irrationality measure of `log2 3` below `14.3`. Neither can reach `Dsc ~ ln p`.

Why the obvious alternatives fail (assessment from the source report's section 3; not re-checked): exact divisibility chaining reproduces the normal form and then the cycle equation; finite-depth sieves see only `J` modulo a power and are defeated by scaled systems; the one-variable sparse-polynomial form of the cycle condition has too many terms for S-unit methods; Theorem CX needs a value range `e^(L Dsc)/delta`, which is void once `Dsc >> ln p`.

## 8. Scripts

| script | content |
|---|---|
| `vb1_bo.py` | Kraft count, admissible `r`, BO-G constants, CF of `eta_2`, BO-ALL tail scan (both counts), per-`q` thresholds |
| `vb1_join.py` | the five cases of BO-ALL and their join; integrality of all pure row-2 words with `p <= 12` |
| `vb1_lift.py` | lift lemma, grid lemma, window counts, band entropy (numerical) |
| `vb1_swap.py` | swap-distance maxima, the 3-swap counterexamples, Lemma SW2 (exhaustive) and Lemma SW-10 (random) |
| `vb1_sanity.py` | Lemma NF, Lemma M7 and Theorem CX on genuine cycles of scaled systems |

Commands and runtimes are in [../README.md](../README.md), section 6, and [../scripts/MANIFEST.txt](../scripts/MANIFEST.txt).
