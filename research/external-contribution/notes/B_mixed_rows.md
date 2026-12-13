# Route B: counting and bootstrap bounds for mixed fixed-bridge rows

**Status summary.**

- **Proved and independently re-checked:** the foundation lemmas, MIX-TOP, MIX(i), Theorem B, and B-GEN (V2, V4, V6).
- **Floating-point bootstrap:** the bootstrap numerics use double precision with outward safety factors (`1 + 1e-12` on window lengths, `1 + 1e-9` on results). They do not use interval arithmetic. Statements that depend on them are marked **[FLOAT]**. An interval-arithmetic re-run is still outstanding and would upgrade them.
- **Exact computation:** the `L3` values and the continued-fraction records.
- **Author-only:** Theorem EQ, NOGO-1/2, Lemma TR, and the walls W1-W6. They are marked below.

## 0. Setting

**Letters.** A letter `(a,t)`, with row `a in {0,1,2}` and increase `t >= 0`, is the block

```text
2^(d_a + t) y' = 3^(q_a + t) y + J_a 2^t,   (q,d,J) = (3,5,7), (3,5,6), (8,13,2016).
```

These are A11 blocks: `1^(1+t) 2 2`, `1^(2+t) 3`, `1^(6+t) 2 5`.

**Words and walk.** A cyclic word of `p` letters has, at position `l`, the letter gain `g_l = D_l ln2 - Q_l ln3`. Define:

- the walk `phi_x = sum_{k<x} g_k`, with `delta = phi_p > 0`;
- `eps = delta/p`, and the drift-corrected walk `phi~_x = phi_x - x eps`;
- the depth `H_x = max phi~ - phi~_x`;
- `K = 1/(e^delta - 1)` and `omega_x = J_(x-1)/2^(D_(x-1))`.

`omega` does not depend on `t`: it is `7/32`, `6/32` or `2016/8192`.

**Mixed counts.** Let `n01` be the number of row-0/1 letters and `n2` the number of row-2 letters. Then

```text
delta = n01 ln(32/27) + n2 ln(8192/6561) - T ln(3/2),
Tmax(n01, n2) = floor( (n01 ln(32/27) + n2 ln(8192/6561)) / ln(3/2) ).
```

A positive gap means `T <= Tmax`. `T <= Tmax - 1` is equivalent to `delta >= ln(3/2)`.

## 1. Foundation lemmas (proved; V2, V6)

- **C1 (determinism).** In an integral cycle every intermediate value is an odd integer. Hence the letter at position `c` is determined by `y_c`:
  - row 0 forces `t = v2(y)`, row 1 forces `t = v2(y) - 1`, row 2 forces `t = v2(y) - 5`;
  - the three residue conditions `3^(3+v) u == 25 (mod 32)`, `== 7 (mod 16)` and `== 1 (mod 32)` are pairwise incompatible.

  So the `p` values of a primitive integral word are distinct.
- **C2 / C2' (congruences).** If the same right factor `u` follows positions `c` and `c'`, then `y_c == y_c' (mod 2^(D_u))`. If the same left factor `w` ends at `c` and `c'`, then `y_c == y_c' == f_w(0) (mod 3^(Q_w))` in `Z_(3)`.
- **G-gen (exact size identity).** This is the repository's gap identity in walk form:

  ```text
  y_c (e^delta - 1) = sum_{k=c}^{c+p-1} omega_(k+1) e^(phi_(k+1) - phi_c),
  hence  K e^(H_c) G < y_c <= K e^(H_c) e^delta G,   G := sum_x omega_x e^(-H_x).
  ```
- **CNT (counting theorem, single row, B2).** Let `w` be a primitive integral word. For every `L`,

  ```text
  p <= sum over distinct length-L factors u of ( floor((Y* - 1)/X_u) + 1 ),
  X_u = 2^(D_u),   Y* = (Jmax/A) mu^(Dsc - T/p) / (e^(delta/p) - 1),
  ```

  where `Dsc` is the discrepancy `max_j d_j - min_j d_j`, with `d_j = jT/p - S_j`.

## 2. Class bounds and bootstrap (proved; V4, V6) [FLOAT]

Let `P_h = {c : H_c <= h}`. By G-gen its values lie in an interval of length `V(h) = K G (e^(delta+h) - 1)`.

Partition `P_h` along any antichain of the tree of right factors (2-adic) or of left factors (3-adic). A node with modulus `X` holds at most `floor(V/X) + 1` positions (C1 + C2). Only admissible children count: admissibility is the size bound on `t` from C1 + G-gen, together with the ballot `depth >= 0`. This gives `N(h) <= min(Cap_R, Cap_L)`.

Bootstrap: `G <= Gamma(G) = omega_max sum_n e^(-psi_G(n))`, where `psi_G(n) = inf{h : Cap(h) >= n}`. The shift argument gives `Gamma(lam G) <= lam Gamma(G)`. So a single `G0` with `Gamma(G0) < G0` gives `G <= G0` for every `p`.

Counting exponents (Kraft sums) for rows `{0,1,2}`, any `t`:

- right classes: `alpha = 0.54203`;
- left classes: `alpha3 = 0.48760`, the root of `(2*3^(-3a) + 3^(-8a))/(1 - 3^(-a)) = 1`.

## 3. Lemma TOP3 and the exact values L3(N) (proved; V6; values exact)

```text
LEMMA TOP3.  Let c1 be a global maximum of phi~.  Every left factor w ending at c1 is contracting
(2^(D_w) > 3^(Q_w), and every suffix too), and y_c1 == f_w(0) (mod 3^(Q_w)).  Hence
    y_c1 >= L3(N) := min over leaves of the backward contracting tree (cut at Q_w >= N)
                     of the least positive integer == f_w(0) (mod 3^N).
```

For rows `{0,1,2}`, any `t`:

| `N` | `L3(N)` |
|---|---|
| 3 | 9 |
| 6 | 117 |
| 15 | 24,728 |
| 30 | 2,167,640,618 |
| 33-42 | 2,203,247,165 (a genuine plateau) |
| 45 | 441,521,100,365 |

These values were computed by exact full enumeration and reproduced independently by V6.

Exact branch-and-bound (author-only) extends this to `N = 66`: `24,113,784,821,849,053,554`.

Single-row trees (V6):

| tree | `N` | `L3(N)` |
|---|---|---|
| row 0, `t <= 1` | 90 | `2.654e36` |
| row 1, `t <= 1` | 90 | `6.102e36` |
| row 0, any `t` | 70 | `3.114e26` |
| row 2, `t <= 1` | 200 | `1.0357e89` |

## 4. Mixed rows, arbitrary increases

```text
THEOREM MIX-TOP [FLOAT; V6].  Let w be a PRIMITIVE word over {(a,t): a in {0,1,2}, t >= 0} with
T <= Tmax(n01,n2) - 1.  Then w is nonintegral, for every p.
```

*Proof.* Integral implies `L3 <= y_c1 <= K G e^delta <= G*/(1 - e^-delta)`.

For `delta >= ln(3/2)` the bootstrap gives `G* <= 2.02495`, so `Y1 <= 6.075`. But already `L3(3) = 9`: the letter before `c1` is a base letter, so `y_c1` is congruent to 23 or 12 mod 27, or to 0 mod 9. This is a contradiction, with margin 19x against `L3(6) = 117`. QED

```text
THEOREM MIX [FLOAT; V6 for (i); author-only records for (ii)].
 (i)  Every PRIMITIVE mixed word (rows 0,1,2, any increases) with delta >= 7e-7 is nonintegral.
 (ii) Every mixed word (primitive or not) with p <= 22291 is nonintegral.
```

*Coverage for (i)* (`Y1` against `L3(45) = 4.415e11`):

| `delta` interval | `Y1` bound |
|---|---|
| `[0.1, ln mu]` | 98.1 |
| `[0.01, 0.1]` | 7577 |
| `[1e-3, 1e-2]`, ..., `[7e-7, 1e-6]` | `G0 = 0.97 L3 (1 - e^(-dlo))` with `Gamma(G0) <= 2.573e5 < G0`, hence `Y1 <= 4.283e11` |

*Proof of (ii).* At `T = Tmax` we have `delta = {kz} ln(3/2)`, where `k = 2 n01 + 5 n2` and `z = ln3/ln(3/2)`. This holds because `eta_0 = 2z - 5` and `eta_2 = 5z - 13`; V6 checked this identity.

The records of `{kz}` were computed by the author: exact semiconvergents at 300 digits, cross-checked by brute force over `n01 + n2 <= 6000`. The first `k` with `delta < 7e-7` is `k = 111457`, and the minimum of `delta` over `k < 111457` is `3.66e-6` (at `k = 46408`). Since `k <= 5p`, this covers every `p <= 22291`.

A non-primitive word has the same cycle as its root, whose `p` is smaller. QED

Not used: Laurent, continued-fraction gap bounds, any climbing lemma.

## 5. Single rows

- **Theorem B** (rows 0 and 1, increases `t_i in {0,1}`; V4) [FLOAT].
  - (i) Every word with `p < 111457` is nonintegral.
  - (ii) Every primitive word with `T <= Tmax(p) - 1`, or with `T = Tmax` and `delta >= 7.8e-7` (row 0) resp. `3.9e-7` (row 1), is nonintegral for every `p`.
  - The case `T <= 1` is direct. `T = 0` gives `y = J/5` (resp. `2016/1631`). `T = 1` gives `7/3 >= 2161`, which is impossible.
  - For row 2, every 0/1 word with `p < 1,305,911` is nonintegral.
- **B-GEN** (row 0, arbitrary increases; V4) [FLOAT]. Every **primitive** word with `T <= Tmax - 1` is nonintegral. This is contained in MIX-TOP.
- **Large-p thresholds** [FLOAT]. Each is the bootstrap compared with the exact `L3`, plus exact minima of `delta(p, Tmax)`. V6 re-ran the worst coverage interval of each family and the exact minima; the remaining intervals are author-only.
  - Row 0 or row 1 with `t in {0,1}`: every word with `p < 748445381835876705272758754269` (~`7.5e29`) is nonintegral.
  - Row 2 with `t in {0,1}`: every word with `p < 4.717e79` is nonintegral.
  - Row 0 with arbitrary `t`: every word with `p < 2714391114450346577` (~`2.7e18`) is nonintegral.
- **CNT-a** (V2, constants corrected). An integral primitive 0/1 word of row 0 has `Dsc >= 8.4225 ln p - 33.99` for `p < 10^499`. Row 1 has `-33.61` in place of `-33.99`; row 2 has `Dsc >= 28.1529 ln p - 62.72`. These extend to `p < 10^150509` via Theorem G. Beyond that they are **open**.
- **Swap words from the author's extension-7 addendum** (not in the repository). The two "64-swap" stress words have rows 0/1, `p = 260495174761`, `T = 109153360910 = Tmax` and `delta = 7.79694e-13`. Both are nonintegral by CNT (V3): true `Dsc = 1.4125`, `N_16 = 94` distinct factors, certified for every `L >= 10`. No Laurent bound and no continued-fraction bound is used.

## 6. What the 3-adic data can and cannot do (author-only, B5)

- **Theorem EQ.** `L3(N)` is non-decreasing, and `lim L3(N) = min(S_Lambda intersect Z_>0)`, where `S_Lambda` is the set of 3-adic values that have an infinite contracting backward chain. An integral cycle forces `L3` to be bounded. Conversely, a bounded `L3` gives either an integral cycle or an infinite contracting backward integer orbit (Koenig's lemma). So any analytic bound `L3(N) -> infinity` would by itself prove the absence of all cycles for the alphabet. It is **stronger** than the target, not a reduction to something easier.
- **NOGO-1.** For the Syracuse alphabet with exponents in `{1,2}`, `L3(N) = 1` for all `N` (the trivial cycle). Tree growth, contraction and ballot data alone therefore cannot force `L3 -> infinity`. This corrects a heuristic remark in the author's B4 report; no theorem was affected.
- **NOGO-2.** Replacing `J_a` by `J_a Delta_w` keeps every tree, exponent and ballot datum unchanged, but creates an integral cycle. Any proof must use the arithmetic of the specific `J`.
- **Lemma TR.** All same-orbit left-factor congruences form one nested chain on a single 3-adic number; the moduli of different positions never multiply.
- **Thinness.** `#(S_Lambda intersect [1,Y]) <= C Y^0.4876`. This excludes no individual value.

## 7. The alpha0 = 1 wall (author-only, B4; the method statements are proved)

For the full A11 alphabet, `sum 2^(-D) = 1`: the 2-adic classes partition `Z_2` (Terras-Everett).

- **W1.** 2-adic class counting has exponent exactly 1.
- **W2.** At exponent 1 the bootstrap integral `Gamma(G) ~ (1/3) int e^(-h) dCap(V(h))` diverges linearly in the depth range, which is unbounded a priori.
- **W3.** The ballot tilt does not help: `theta + exponent = log2(1 + 3^theta) >= 1`.
- **W4.** The 3-adic side has exponent `log_3 K >= 1` for `K >= 3` letters per step.
- **W5.** CRT-combined classes never beat the smaller exponent.

So single-position class counting closes an alphabet only when `min(alpha_R, alpha_L) < 1`. This works for the three fixed rows (`0.4876`) but not for arbitrary bridges. Bounded depth oscillation is the only regime in which the full alphabet closes, and that regime is already covered by classical m-cycle results.

## 8. Open

- `T = Tmax` with `delta < 7e-7` for mixed rows (`k = 2 n01 + 5 n2 >= 111457`).
- `T = Tmax` beyond the single-row thresholds above.
- Non-primitive words whose root is open.
- Arbitrary bridges.
