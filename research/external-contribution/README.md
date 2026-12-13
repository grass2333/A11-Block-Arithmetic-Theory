# External contribution: Legendre chains, continued-fraction gaps, and counting bounds for A11 cycles

> **Scope.** These are partial exclusions only. **Nothing here proves the Collatz conjecture, and nothing here proves that nontrivial cycles do not exist.**
>
> **How this was produced.** The material was prepared with AI assistance (Claude agents) as an external contribution. Every result marked "independently re-checked" was re-derived in a separate verification run (V2-V11; VB1, VS3 and VW2 for the pure row-2, segment and word-side notes). Each run re-did the proof by hand and re-implemented the computations in its own code, without importing the author's scripts.
>
> **What this is not.** This is not peer review, and it is not formal proof-kernel verification: no Lean or Coq formalisation covers any statement below. Some proofs are computer-assisted. Several of them use **floating-point bootstraps with outward safety factors rather than interval arithmetic**; these are marked [F] in the tables.

**Statuses used below.**

- **Proved (independently re-checked).**
- **Proved (author-only check, not independently verified).**
- **Computational:** the result is an exact or rigorous computation.
- **External dependency:** the result depends on Bařina's verification below `2^71`, on Rhin's bound, or on other literature.

The notes linked from the tables give definitions, statements and proofs. [The Laurent-replacement note](notes/L_log_gap.md) is a prerequisite for several of the others.

> **Baseline repository.** Throughout this directory, "the repository", "repository statement" and the paper refer to the author's [A11-Induced-Collatz-Cycle-Analysis](https://github.com/selectist377/A11-Induced-Collatz-Cycle-Analysis), pinned at commit [`0b1aec3`](https://github.com/selectist377/A11-Induced-Collatz-Cycle-Analysis/tree/0b1aec3950a747afb68e513a028f582955ff6beb). The definitions (complete A11 returns, blocks `2^D y' = 3^Q y + J`, rows, defects, `Delta`, `delta`, `T`, `Tmax`) are those of that repository's paper.

## 1. Which repository statements change

The baselines are the paper [paper/main_en.tex](https://github.com/selectist377/A11-Induced-Collatz-Cycle-Analysis/blob/0b1aec3950a747afb68e513a028f582955ff6beb/paper/main_en.tex) and the [fifth](https://github.com/selectist377/A11-Induced-Collatz-Cycle-Analysis/blob/0b1aec3950a747afb68e513a028f582955ff6beb/research/extension5/README.md) and [sixth](https://github.com/selectist377/A11-Induced-Collatz-Cycle-Analysis/blob/0b1aec3950a747afb68e513a028f582955ff6beb/research/extension6/README.md) extensions of the baseline repository.

| Repository statement (baseline) | This contribution | Status |
|---|---|---|
| `thm:mainfinite`: no nontrivial cycle with `p <= 26` complete A11 returns (`2^32`), or `p <= 81` (Bařina `2^71`) | No nontrivial cycle with **`p <= 33`** (`2^32`), or **`p <= 90`** (Bařina `2^71`). [Route A](notes/A_legendre_34_91.md) | Proved (independently re-checked, V8 + V9). External dependencies: the `2^71` bound; Rhin's bound (or the repository's Laurent specialisation) for `Q > 10^150510` |
| `thm:defect` (extension 5): Laurent for `p >= 2048` plus 6,136 exact endpoints | Statement unchanged. The proof needs the continued fraction only, for `p < 10^150509`; the finite part is the single case row 2, `(p,t) = (2,1)`. [Route L](notes/L_log_gap.md) | Proved (independently re-checked, V6) |
| `thm:multidefect` (extension 6): run of `>= ceil(p/4)` unchanged blocks; Laurent for `p >= 8192` plus 24,568 endpoints | (a) The endpoint list is not needed. (b) A run of `r + 1 >= 0.0490 p + O(ln p)` unchanged blocks suffices (rows 0, 1; `0.0246 p` for row 2). [Single rows](notes/S_single_row.md) | Proved (independently re-checked, V6 / V) |
| Extension-6 corollary: at most **two** positive increases are excluded | At most **26 / 68 / 420** positive increases (rows 0 / 1 / 2) are excluded for every `p`; for row 0, at most 28 gives nonintegrality. [Single rows](notes/S_single_row.md) | Proved (independently re-checked, V); computer-assisted |
| "Arbitrary mixtures of bridges and fully dispersed multi-exception words remain open" | Partial progress for words that mix the three fixed-bridge rows with arbitrary increases: every primitive word with `T <= Tmax - 1`; every primitive word with `delta >= 7e-7`; every word with `p <= 22291`; for every `p`, every word with at most 5 segments (maximal runs of one letter), and every pure row-2 word of discrepancy `<= 1 + 1433/1514`. Structured families of arbitrary bridges (route C). [Route B](notes/B_mixed_rows.md), [Route C](notes/C_structure.md), [Segments](notes/SEG_segments.md), [Pure row 2](notes/R2_band_row2.md) | See tables below |

**Not changed.**

- The memory-shift theorem, the A3 region, the joint envelopes and the fixed-modulus obstruction.
- **Hercher's comparison.** `p` counts complete returns, not ordinary local minima, so `p <= 90` is **not** an improvement on Hercher's `m <= 91` (see the paper's eq. `counts`).

**Baselines found only in the author's unpublished extensions 7-9 addendum, not in this repository.** We list them separately so that no reader looks for them here:

| Addendum statement | This contribution |
|---|---|
| `<= 9` adjacent swaps excluded for `p >= 2^21` | Thresholds `p >= 1185 / 1030 / 71` (rows 0 / 1 / 2); row 2 admits up to 19 swaps. Proved, re-checked by V6. For pure row 2, words within **two** adjacent transpositions of a mechanical word are also excluded for every `p` (band class of [Pure row 2](notes/R2_band_row2.md)); a claim that the band class contains all words within 19 swaps is **false** (erratum 18) |
| Two unresolved 64-swap words (rows 0/1, `p = 260495174761`, `T = Tmax`) | Both nonintegral by the counting theorem CNT, with no Laurent and no CF input. Proved, re-checked by V3 |
| Repeated-factor theorem (`ceil(p/4)`) | Sharp form `theta0 p + O(ln p)`. Author-only |
| Mechanical defect words are nonintegral | Re-proved via commutator covariance ([Route E](notes/E_J_arithmetic.md)); see the priority remarks in section 4. For pure row 2 they are also contained in Theorem BO-ALL (`Dsc < 1`), for every `p` |

This directory is named `external-contribution` so that it does not collide with the author's own extension numbering.

## 2. Results by route

[F] marks results that rest on a floating-point bootstrap with outward safety factors. An interval-arithmetic re-run is still outstanding for them.

### Route A: number of complete returns ([note](notes/A_legendre_34_91.md))

| Result | Status |
|---|---|
| Lemma BAND (counting boundaries near the verification bound) gives `>= 33 / >= 90` returns (Theorem A3-1); interval-certified on 207 Stern-Brocot record intervals up to `Q = 4.08e40` | Proved (independently re-checked, V8) |
| Size-only phantom: no argument that uses only the gap identity, the `l`-identity and the sharp height can pass `P = 33 / 90` | Proved (author A3; phantom parameters re-checked by V8) |
| Exact budget identity (ID); per-return formula with `c0 = 0.403910`, `k0 = 0.818948` | Proved (independently re-checked, V9) |
| Lemma LEG-0: a return with `l' >= log2 q + T` forces a continued-fraction convergent of `3^(l+r)/2^e` with a partial quotient of about `2^T` | Proved (independently re-checked, V9) |
| Lemma LEG-1: the budget forces `T >= Tmin` (`16.47` at `P = 33`, `16.18` at `P = 90`) | Proved (independently re-checked, V9) |
| **Theorem A4-1: `>= 34` returns (`2^32`) and `>= 91` returns (`2^71`).** At `P = 33` the finite CF enumeration leaves 0 candidates; at `P = 90` it leaves 5 `q_0` values and 20 starts, all killed by their exact orbits | Proved (independently re-checked, V9); computer-assisted. External dependency for `2^71` |
| Why it stops: at `P = 34 / 91` the open records have relative budget `0.55-0.83`, above the `0.369` the method needs | Proved for the method (author; open intervals confirmed by V9) |

### Route L: explicit logarithmic gap ([note](notes/L_log_gap.md))

| Result | Status |
|---|---|
| Rigorous CF of `log2 3` to `q ~ 10^150510.9` (292,160 terms), and CFs of `eta_01`, `eta_2` | Computational (rigorous integer arithmetic; reproduced by V6 with a different log algorithm) |
| **Theorem G(a):** `|D ln2 - Q ln3| > ln2/((a_(n+1) + 2) Q)` for `q_n <= Q < q_(n+1)`; uniformly `ln(1/|Lambda|) < ln Q + 13.824` (`Q < 10^150510.9`) and `< ln Q + 8.4712` (`Q < 10^499`) | Proved (independently re-checked, V6; constant corrected from 8.471) |
| Theorem G(b): `ln(1/|Lambda|) < 13.3 ln Q + 6.1256` for all `Q` | External dependency (Rhin, via Simons-de Weger; secondary quotation from Lagarias 2009). Needed only beyond `10^150510`, where Laurent also works |
| Laurent is no longer needed for `p, Q < 10^150509`; the extension-5 and extension-6 endpoint lists become unnecessary | Proved (independently re-checked, V6) |
| Main-theorem tail cutoff `2^33.98 -> 2^24.37` (`P = 26`) and `2^72.61 -> 2^62.06` (`P = 81`); this alone does not improve 26/81 | Proved (author-only check, not independently verified) |

### Single fixed-bridge rows with increased ascents ([note](notes/S_single_row.md))

| Result | Status |
|---|---|
| Theorem S: a run of `r` unchanged blocks with `r + 1 >= theta0 p + (ln p)/ln b + c` gives nonintegrality (`c = 2.9604642 / 2.3989932 / 1.1819934` for `p < 10^499`; all-`p` forms via Rhin) | Proved (independently re-checked, V and V6; row-2 constant corrected) |
| Defect count: `<= 26 / 68 / 420` positive increases (rows 0 / 1 / 2) are excluded for every `p`; for row 0, `<= 28` gives nonintegrality | Proved (independently re-checked, V; exact decisions on the finite fronts, complete searches at `p = 74 / 284`) |

### Route B: counting and bootstrap for mixed rows ([note](notes/B_mixed_rows.md))

| Result | Status |
|---|---|
| Determinism C1, congruences C2/C2', size identity G-gen, counting theorem CNT | Proved (independently re-checked, V2, V6) |
| Lemma TOP3: the value at the walk maximum is `>= L3(N)`; `L3(45) = 441,521,100,365` | Proved (V6); value computational (exact, reproduced by V6) |
| `L3(66) = 24,113,784,821,849,053,554` (exact branch-and-bound) | Computational (author-only) |
| **MIX-TOP:** every primitive word over rows `{0,1,2}` with arbitrary increases and `T <= Tmax(n01,n2) - 1` is nonintegral, for every `p` | Proved (independently re-checked, V6) [F] |
| **MIX(i):** every primitive mixed word with `delta >= 7e-7` is nonintegral | Proved (independently re-checked, V6) [F] |
| **MIX(ii):** every mixed word with `p <= 22291` is nonintegral | Proved. The identity `delta = {kz} ln(3/2)` was re-checked by V6; the record computation of `{kz}` is author-only [F] |
| Theorem B (rows 0/1, increases in `{0,1}`): all words with `p < 111457`; all primitive words with `T <= Tmax - 1` or with `delta >= 7.8e-7 / 3.9e-7`. Row 2: all words with `p < 1,305,911` | Proved (independently re-checked, V4) [F] |
| B-GEN (row 0, arbitrary increases, primitive, `T <= Tmax - 1`) | Proved (independently re-checked, V4) [F]; contained in MIX-TOP |
| Single-row thresholds: rows 0/1 with `t <= 1`, `p < 7.48e29`; row 2 with `t <= 1`, `p < 4.72e79`; row 0 with any `t`, `p < 2.71e18` | Proved [F]. V6 re-checked the worst interval of each family and the exact minima of `delta`; the other intervals are author-only |
| CNT-a: an integral primitive 0/1 word has discrepancy `>= 8.4225 ln p - 33.99` (row 0, `p < 10^150509`) | Proved (independently re-checked, V2; constants corrected) |
| Theorem EQ: `lim L3(N) = min(S_Lambda intersect Z_>0)`; an analytic bound `L3 -> infinity` would be **stronger** than the no-cycle theorem for the alphabet | Proved (author-only check, not independently verified) |
| NOGO-1 (Syracuse `K = 2`: `L3 = 1` for all `N`); NOGO-2 (`J -> J Delta_w` rescaling); Lemma TR (same-orbit 3-adic constraints form one chain) | Proved (author-only check, not independently verified) |
| Wall `alpha0 = 1` (W1-W5): single-position class counting cannot close the full A11 alphabet | Proved as a statement about the method (author-only) |

### Route C: repeated factors and structured families ([note](notes/C_structure.md))

| Result | Status |
|---|---|
| Window lemma; 2-adic `J`-injectivity; Theorem R; H2 (corrected box, exceptional set empty); K2 (finite lists empty); M_g-pert (corrected threshold); IET3 (with the no-vanishing-window proviso); IET3-F1 | Proved (independently re-checked, V3, V5) |
| C4: F3 (exceptional set empty); R* for arbitrary A11 blocks; Lemma PSI in the corrected form `Disc - |lambda(w)| <= psi <= Disc`; finite Kesten lemma; (321) induced rotation | Proved (independently re-checked, V7) |
| C4: IET-k (complexity `<= (k-1)L + 1`; tables with `ell = 36.524` valid only for `Q < 6.547e10`); ROT / K2-general (`p0` table corrected); H2-gen (`D >= 184 dmax + 50 log2 D + 230` gives nonintegrality) | Proved (independently re-checked, V7) |
| C5: R*-LOC with local heights; psi-free long-repeat lemma `D_V < 0.369 D + 0.631 L0`; Knight-theta; height profile | Proved (independently re-checked, V8) |
| C5: integer Rauzy-Veech induction (S-adic form of every single-cycle integer IET); Theorem OR (`psi` bounded by Rauzy sums); `k = 2`: `Disc <= 9 |lambda_1 - lambda_2|` | Proved (independently re-checked, V8) |
| C5: Theorem OR-N, plateau lemma, criteria 2.6 | Proved (author-only check, not independently verified) |
| C5: depth-`d` Christoffel hierarchies over any A11 leaves: `D >= C_d dmax` gives nonintegrality (depth up to about `log2 log2 D`); unbounded depth is impossible without restricting the nodes | Proved (independently re-checked, V8) |
| C6 (sections 1-2): FACT H; **Theorem ROT** for rotation-induced codings with ghosts (`w` primitive, `Delta > 0`): `D < c_r' (L0 + 2 Var + dmax)` | Proved (independently re-checked, V11) |
| C6: **Corollary K3** (`w` primitive, `Delta > 0`): every single-cycle integer `k`-IET coding with `k <= 3` (permutations BA, BCA, CAB, CBA; any lengths; any A11 letters) is nonintegral once `D >= 200 dmax + 31 log2 D + 274` | Proved (independently re-checked, V11; uniform form repaired via `Var < (4 + 2 theta) dmax`) |
| C6: **Theorem DUAL** (general single-cycle integer `k`-IETs: `D < c_k (L0 + min(A*, B*) + dmax)`), with its refined form | Proved (independently re-checked, V11) |
| C6, section 3 onward | Unfinished; not claimed |

### Route E: arithmetic of the numerators ([note](notes/E_J_arithmetic.md))

| Result | Status |
|---|---|
| Identity 1.1 and Lemma EQUIV: `Delta | (W_i - W_j)` iff `(Delta/g_ij) | W` (pair conditions are essentially the whole condition) | Proved (independently re-checked, V10) |
| Lemma BIN: `N | 2^D - 3^Q` and `N | 2^E - 3^F` (or `2^a 3^b +- 1`) with `det != 0` imply `N < exp(1.0077 sqrt(det))`. Classical-type pigeonhole argument; **not claimed as new** | Proved (independently re-checked, V10; constant corrected) |
| Commutator covariance: `X_(Y,YZ) = 2^(D_Y) X_(Y,Z)` and `X_(YZ,Z) = 3^(Q_Z) X_(Y,Z)`; three-line proof of `gcd(Delta,W) | 6-free(X_xy)` for primitive Christoffel arrangements | Proved (independently re-checked, V10) |
| Two-letter factorisation `J_S - J_S' = X_xy * (area polynomial)`; `#diff <= 2 A_k` | Proved (independently re-checked, V10) |
| Exchange lemma; Theorem EX (constant 1.4538); Theorem HALF (ell-free); Theorem AREA-2 (`det != 0` branch under `ell < 2.0926 p - 2.807` for row 0; `det = 0` branch for any `delta`) | Proved (independently re-checked, V10; corrections applied) |
| Single-row `T = Tmax` gap: integral implies `(Delta/gcd(Delta,7)) | P_0k`, which implies `(Delta/g) | W`, where `P_0k` has `>= c p/log p` S-unit terms | **Reduction only, no exclusion** (independently re-checked, V10) |

### Pure row 2: band words ([note](notes/R2_band_row2.md))

Pure row 2 means every letter is `(2, t)`, `t >= 0` arbitrary. `Dsc` is the discrepancy of the increment word (the oscillation of the drift-corrected walk divided by `ln(3/2)`).

| Result | Status |
|---|---|
| Normal form `y_i = 9 * 2^(t_i+5) x_i`, `2^(13+t_(i+1)) x_(i+1) = 3^(8+t_i) x_i + 7`; mod-7 dichotomy (if `6` does not divide `T`, then `63` divides every `y_i`) | Proved (independently re-checked, VB1) |
| Theorem CX: `y <= omega p e^(L Dsc)/(1 - e^-delta)` at every element, and `p <=` number of distinct windows `<=` number of reachable 3-adic classes; Kraft count `N(m) <= r^(m-1)`, `r = 1.232055` | Proved (independently re-checked, VB1; constant `1/delta + 1` corrected in this note) |
| **Theorem BO-G:** every integral pure row-2 cycle with primitive period `p < 10^150509` has `Dsc > 8.0512236 ln p - 35.928129` (any increments) | Proved (independently re-checked, VB1). Uses Theorem G(a) only |
| Lift lemma and grid lemma (band words of `l` letters: at most `2(l+1) 2^(floor(l/q) K + min(l mod q, K))`) | Proved (independently re-checked, VB1) |
| **Theorem BO-ALL:** every pure row-2 word with `Dsc <= 1 + 1433/1514 = 1.9464993` is nonintegral, for **every** `p` | Proved. Middle range and tail independently re-checked (VB1, which also repaired the tail); the case split for `p <= 110` is new in this note (script-checked, not independently re-checked). External dependency: Rhin's bound for `p >= 10^150509` |
| Containment: Christoffel words (`Dsc < 1`); oscillation `<= 0.63` (`Dsc <= 1.554`); words within two adjacent transpositions of a mechanical word (Lemma SW2); `2^(p - Tmax)` words with linearly many swaps (Lemma SW-10). **Not** contained: three swaps (explicit word, `p = 100003`, `Dsc = 1.99998`) | Christoffel, oscillation and counterexample: independently re-checked (VB1). SW2 and SW-10: proved in this note, script-checked |
| Band entropy `h(1.5) = 0.500`, `h(1.945) = 0.780`, `h(2.0) = 0.812` bits per letter | Numerical (floating point; used in no proof) |
| Missing lemma ML2 (two-sided pointwise avoidance for row 2) | Open |

### Segments ([note](notes/SEG_segments.md))

A segment is a maximal cyclic run of one letter `(row, t)`; `m` is the number of segments.

| Result | Status |
|---|---|
| m-term closed form `(y_c - xi_c) Delta = sum (xi_l - xi_(l+1)) 2^(D(c..l)) 3^(Q(l+1..))`; Lemma DIV (`b^r` divides `v_i`, `v_i != 0`); Lemma 0 (an integral cycle has a falling segment); depth lemma | Proved (independently re-checked, VS3; Lemma 0 added by VS3) |
| **Theorem SEG:** `p <= F(m, Lambda)`, with `F ~ 6.13 (ln(mp) + 18.79) e^(0.0502649 (m-1))`; equivalently more than `m0(p)` segments, `m0(1e12) = 435`, `m0(1e20) = 796`, `m0(p)/ln p -> 1/w01 = 19.8946` | Proved (independently re-checked, VS3); interval arithmetic. Inputs: Theorem G(a), Laurent beyond `10^150509` |
| **Theorem SEG-5:** no integral three-row word has `m <= 5` segments, for any `p` (1,688,770 words tested exactly) | Proved (independently re-checked, VS3); computer-assisted |
| Via MIX(ii): no integral word with `m <= 94` segments; alternating `(2,0)`-run / falling families up to 278 segments | Proved; recomputed in interval arithmetic for this note. Status inherited from MIX(ii) (record computation author-only) [F] |
| Theorem SEG-B (powers of blocks of length `<= ell`), with three corrections (all-rising term, `ell <= 14763`, determinism C1 as input) | Proved (independently re-checked, VS3; corrections applied) |
| Size phantoms (`m = 521`, `p = 1,908,151,184,689`, `p/F = 0.085`): size-only refinements cannot exclude more than about `ln p / w01` segments | Computational (interval re-check by VS3); a statement about size-only arguments |

### Word side and obstructions ([note](notes/W_word_side.md))

| Result | Status |
|---|---|
| One-variable form `C_w == sum j_k T^(e_k) (mod Delta)` with `e_k = DQ + lambda_k + Q t_k + c_r`; integral iff `theta^D - 3` divides `F_w(theta)` in `Z[1/6][2^(1/Q)]` | Proved (independently re-checked, VW2; the `Q t_k` term corrected) |
| Theorem LS: every divisor `M` of `Delta` with `M <= K + 1` (K swap sites with commutators prime to `M`) divides `C_w'` for some rearrangement `w'` with the same `(Q, D)` | Proved (independently re-checked, VW2) |
| Fourier floor: `N/M + (1/M) sum_{a != 0} abs(A^(a)) >= 1` for every multiset | Proved (independently re-checked, VW2). Scope: bounds via `sum abs(A^(a))` only |
| Word-count exponent `0.42743` bits per unit `D` (not `0.417`); `N3/Delta = 2^-34.28` at `(41,65)`, `2^-273.03` at `(306,485)`; exact calibration at `(41,65)` | Computational (exact; VW2) |
| NOGO-DEN: `gcd(Delta, C_w) <= Delta^theta` fails for Syracuse words (`3x+29`: `theta = 0.917`; `3x+5`; `3x+563`: `0.978`) | Proved by explicit example (VW2) |
| Scaled systems `J' = kJ`, `k <= 1500`: 16 integral cycles, all `p <= 2`, none for `k = 1` | Computational, complete only within the searched ranges (VW2) |
| Neighbouring convergents: `gcd(Delta_n, Delta_(n+1)) = 1` | Proved (VW2) |
| Missing Lemma W and its sufficient form GCD-theta | Open |

## 3. Walls and what stays open

**Route A.**
- No combination of the size constraints passes `33 / 90` (the size-only phantom).
- The two-step Legendre chain needs relative budget `< 0.369`.
- A `P`-independent "near-maximal returns force a large minimum" lemma is unavailable. By Terras' bijection every finite return pattern is realised.

**Route L.**
- The CF bound is proven only up to `10^150510.9`.
- Beyond that only `13.3 ln Q` (Rhin) or `O(ln^2 Q)` (Laurent) is available. So CNT-a beyond `10^150509` is open. For pure row 2, Theorem BO-ALL closes the band class `Dsc <= 1.9465` for every `p` (with Rhin beyond `10^150509`), but the bound growing like `ln p` (CNT-a, BO-G) is still open there.

**Pure row 2, segments, word side.** Each route ends at a pointwise statement of Erdős-ternary type that no known technique proves effectively:
- **ML2** (pure row 2): a value with a long contracting backward row-2 orbit and a long forward row-2 orbit above it must be large. After BO-G and BO-ALL the open words have `T = Tmax` and `Dsc > 8.05 ln p - 35.93`; typical words have `Dsc ~ sqrt(p)`.
- **Segments:** about `19.9 ln p` segments are excluded, typical words have `rho p`; the size phantoms show that size-only refinements cannot close this exponential gap. A `k`-segment height lemma would need `k ~ rho p/(20 ln p)`.
- **Lemma W / GCD-theta** (word side): `Delta` does not divide `C_w` for long three-row words with small gap, or `gcd(Delta, C_w) <= 2^(theta D)` with `theta < 1`. Theorem LS rules out small moduli, the Fourier floor rules out the usual equidistribution bounds, NOGO-DEN shows that the analogue for Syracuse words is false, and scaled systems show that `J` must be used exactly.

**Route B.**
- For the full A11 alphabet the counting exponent is exactly 1, and the bootstrap diverges (`alpha0 = 1` wall).
- 3-adic data are invariant under `J -> J Delta_w` (NOGO-2), and same-orbit 3-adic constraints collapse to one chain (TR).
- Open: `T = Tmax` with `delta < 7e-7` (mixed rows), `T = Tmax` beyond the single-row thresholds, and non-primitive words whose root is open.

**Route C.**
- An integral cycle must be de Bruijn-like at weight scale `~ 2 log2 p + psi`: full complexity, all windows distinct.
- Open: generic `k`-IETs with `k >= 4`; hierarchies of depth between about `log log D` and `log D`; arbitrary bridges in general.

**Route E.**
- The residual single-row gap is an S-unit divisibility problem with `>= c p/log p` terms.
- Already three terms are beyond effective methods (assessment).

**Not addressed.** General bridge mixtures, the narrow gap `T = Tmax` with tiny `delta`, full-complexity words, multi-term S-unit divisibility, and of course the existence of cycles in general.

## 4. Priority and literature remarks

- **Christoffel mechanism.** The Christoffel / two-letter results (the `gcd(Delta,W) | 7` theorem for Christoffel defect words, the two-letter and super-letter theorems, Knight-theta) apply at block and super-letter level the mechanism of K. Knight: HAL preprint 2023, Thm. 5.4, and "Collatz high cycles do not exist", Discrete Math. 349(3) (2026) 114812. They also relate to Halbeisen-Hungerbühler (1997) and to the Christoffel-word literature (Berstel et al.; Borel-Laubie; Pirillo). Knight's papers should be cited as the closest prior result.
- **CNT.** We found no prior source for the counting theorem.
- **Rhin's bound.** It was read only as quoted in Lagarias (2009). The primary texts, Rhin (1987) and Simons-de Weger (2005), were not accessed. Theorem BO-ALL uses it for `p >= 10^150509`; there the repository's Laurent form is not strong enough.
- **Lemma BIN.** It is a standard pigeonhole-type argument.
- **Segments.** Theorem SEG is modelled on R. P. Steiner's 1-cycle theorem (Proc. 7th Manitoba Conf. on Numerical Mathematics, 1977) and on the m-cycle bounds of J. Simons and B. de Weger (Acta Arith. 117, 2005); C. Hercher (J. Integer Seq. 26, 2023) extends the latter for the Collatz map. Our segments are runs of one A11 letter, so the numbers are not comparable. These papers were used as templates only.
- **Theorem LS** uses only the elementary two-element case of Chowla's theorem on sums of residue classes (I. Chowla, 1935), proved in the note.
- **Theorem CX and BO-G** use the counting principle of CNT (Route B); the new parts are arbitrary increments, the lift lemma and the all-`p` closure.

## 5. Errata: verifier corrections that change final statements

All of these are already applied in the notes.

1. Theorem G: the uniform constant for `Q < 10^499` is `8.4712`, not `8.471` (V6). `8.471` fails at `q_527` by `1.3e-4`.
2. Route A: `c0 = 0.403910` and `k0 = 0.818948` (V9). The window for the minimum needs the extra condition `P f(M) <= g`, which holds at the values used (V9). At `P = 90` there are 8 tuples, 6 `(q_0,Q_0)` pairs and **5** distinct `q_0` values, not "6 candidates"; 8 of the 20 starts fail after 1 return and 12 after 2 (V9).
3. Lemma PSI: the lower bound is `Disc - |lambda(w)|`. "psi bounded iff Disc bounded" holds only when `|lambda(w)| = O(1)` (V7).
4. IET-k: the tables with `ell = 36.524` hold only for `Q < 6.547e10` (V7).
5. ROT / K2-general with `ellG`, `dmin = 5`: `p0 = 1729` for `Psi <= 2`, but `2198` for `Psi = 3` (V7).
6. IET3: finiteness needs the proviso that no window difference vanishes (V3).
7. **Primitive** is required in Theorem H, B-GEN, the all-`p` part of Theorem B, and MIX-TOP / MIX(i) (V2, V4, V6). Non-primitive words reduce to a root that may sit at `T = Tmax`.
8. Theorem B, case `T <= 1`: this uses a direct argument, not Laurent (V4).
9. H2: `psi <= 1.1699 + |u - v|`; the box is `M <= 40`, `p <= 99` (V5).
10. M_g-pert: the corollary threshold is `s <= p/(2 ceil(1 + X))` (V5).
11. K2: the tail `6.5e10 <= Q <~ 3.5e12` needed a longer CF table; it is now covered by Theorem G (V5).
12. CNT-a constants, safe forms: `8.4225 ln p - 33.99` (row 0) and `28.1529 ln p - 62.72` (row 2), not `28.2` (V2).
13. Theorem S, row 2: the constant is `1.1819934`, not `1.036953` (V). The suffices-constants are rounded **up** to `2.9604642 / 1.1819934 / 7.0477704` (V6).
14. MIX-TOP: `Y1 <= 6.075`, not `6.07` (V6).
15. Lemma BIN: the constant is `1.0077`, not `1.0076`; Theorem EX: `1.4538`. For AREA-2 the conditions are `ell < 2.0926 p - 2.807` (row 0) and `ell < 2.0926 p` (row 1). `det != 0` is required for the `g_ij` bound. The Christoffel covariance proof covers only primitive words with `X_xy != 0` (V10).
16. C6 (V11):
    - `c_6 = 41.245`, not `41.27`.
    - FACT H holds on the rotation line with ghosts, with `W >= -nu` (not `W >= 0`).
    - Corollary K3 needs "`w` primitive, `Delta > 0`" in its header.
    - The uniform form `D >= 200 dmax + 31 log2 D + 274` needs the sharp bound `Var < (4 + 2 theta) dmax` for `(321)`. The bound `Var < 6 dmax` is not enough, since `13 c_4 = 200.06 > 200`.
    - The form with `2 log2 D + 17.8` holds only for `Q < 10^150510`.
    - The refined DUAL exponent can be `(1+theta)^(4k)`.
17. A heuristic remark "`L3_(K=2)(N) ~ (3/1.97)^N`" is false: `L3 = 1` (NOGO-1). No theorem used it.
18. Pure row 2 (VB1):
    - **BO-ALL tail.** The original tail argument bounded the last block by `ceil(l/q) K` and checked only five values of `p`; that inequality **fails** for `W = 1.9451783`, `q = 1514` (first at `log10 p ~ 150689.44`, 93,323 values of `l`, deficit up to 640.5 bits). The exact last-block count `floor(l/q) K + min(l mod q, K)` repairs it; the threshold becomes `W* = 1 + 1433/1514 = 1.9464993`, so `Dsc <= 1.945` holds. The slope ratio is `0.998372`, not `0.9975`.
    - **Swaps.** "The band class contains all words within `<= 19` swaps of a mechanical word" is **false**: three swaps can give `Dsc = 1.99998` (`p = 100003`). Only `<= 2` swaps are contained.
    - BO-G holds for the **primitive** period; the sharper constant is `8.0512236 ln p - 35.928129` (needs the sharp G(a) constant 13.82365424, not the rounded 13.824).
    - `1/(1 - e^-delta)` may be replaced by `1/delta + 1`, not by `1/delta` or `1/delta + 1/2` (corrected in this assembly; no constant changes).
    - The oscillation-`0.63` class corresponds to `Dsc <= 1.5538`.
19. Segments (VS3):
    - **Lemma 0** (an integral cycle has a falling segment) is needed: the tables maximise only over `n- >= 1`. Without it `P*(m) = 14, 23, 31, 41` for `m = 2..5`.
    - The heuristic constant is `18.79`, not `18.5`.
    - SEG-B needs the extra term `theta01 C_B'` when every block rises, `ell <= 14763` for the step `e^(g2 (ell-1)) <= e^(0.222 ell)` (the verification report's 14801 is recomputed as 14763.67), and determinism C1 for `v_i != 0`. No table value changes.
    - The size phantoms bound only size-based refinements; they are not integral and fail the actual congruences.
20. Word side (VW2):
    - The one-variable exponent is `e_k = DQ + lambda_k + Q t_k + c_r` (the `Q t_k` term was missing).
    - The heuristic norm size is about 2.5-3 times `(Q/2) log p` in the logarithm (the terms have modulus `e^(phi_k)`); one sampled `(17,27)` word is excluded by the norm criterion.
    - The asymptotic word-count exponent is `0.42743`, not `0.417` (a finite-size value). Margins: `-0.5726` (three rows), `-0.0500` (Syracuse).
    - Calibration at `(41,65)`: the agreement with `1/l` has 5 digits only for `l = 19`; the minimal denominator is `Delta^0.677`, not `Delta^0.69`.
    - The Fourier floor needs no hypothesis `N <= Delta`, but it covers only bounds through `sum |A^|`, not signed cancellation.
    - Theorem LS: `K` counts only sites whose commutator is prime to `M`; it is linear in `p` only for non-concentrated letter multisets.

## 6. Reproduction

Run all commands from the repository root with `python3 -B` (Python 3.9+; use `python -B` where no `python3` command exists). Do not use `-I`: several scripts import sibling modules from their own directory, and isolated mode removes that directory from the import path. Write outputs to fresh paths under `.work/`.

Requirements and preparation:

- **Dependencies.** Scripts marked (mp) need the pure-Python package `mpmath` for interval arithmetic. The others use only the standard library.
- **Paths.** Scripts find their sibling modules relative to their own location. Generated files go under `.work/ext7/` relative to the current directory. The [script manifest](scripts/MANIFEST.txt) lists every script with its arguments.
- **Large JSON.** No input file over 1 MB is shipped. The continued-fraction table is regenerated by the first command below. The scripts that read it take its path as their first argument and default to `.work/ext7/vv6_cf_1M.json`. `vv8_cert.py` and `vv7_f3.py` use the table, if it exists, only for an optional cross-check.
- **CI.** Every script parses under the Python 3.9 grammar, as required by the baseline repository's validator (`tools/validate_publication.py`).

```text
# Route L: rigorous CF of log2 3 and eta (about 4-7 minutes, writes about 2.8 MB; P = 1000003 is the precision used for the stated term counts)
python3 -B research/external-contribution/scripts/vv6_cf.py 1000003 .work/ext7/vv6_cf_1M.json
python3 -B research/external-contribution/scripts/vv6_gconst.py .work/ext7/vv6_cf_1M.json     # (mp) Theorem G constant 8.4712 (true sup 8.47119)
python3 -B research/external-contribution/scripts/vv6_ext.py .work/ext7/vv6_cf_1M.json        # (mp) ext5 / ext6 via CF, swap thresholds, Theorem S constants (about 3 minutes)
python3 -B research/external-contribution/scripts/vv6_ext_all.py .work/ext7/vv6_cf_1M.json    # (mp) interval-arithmetic margins, p <= 1e5 (under 1 minute)

# Route A (each run takes seconds to about two minutes)
python3 -B research/external-contribution/scripts/vv8_cert.py 32 33      # (mp) P <= 32 excluded, P = 33 fails (Theorem A3-1, 2^32)
python3 -B research/external-contribution/scripts/vv8_cert.py 71 90      # (mp) P <= 89 excluded (2^71)
python3 -B research/external-contribution/scripts/vv9_open.py 32 1 34    # (mp) list all open intervals: 0 for P <= 32, 1 at 33, 2 at 34
python3 -B research/external-contribution/scripts/vv9_open.py 71 1 91    # (mp) same for 2^71
python3 -B research/external-contribution/scripts/vv9_leg.py 32 33 630138897 397573379      # (mp) LEG chain: 0 candidates
python3 -B research/external-contribution/scripts/vv9_leg.py 71 90 325919355854421968365 205632218873398596256   # (mp) 20 starts, all killed
python3 -B research/external-contribution/scripts/vv9_stmt.py            # (mp) robustness of the zero-candidate statement
python3 -B research/external-contribution/scripts/vv9_brute.py           # (mp) brute force against the generator: 0 misses
python3 -B research/external-contribution/scripts/vv9_ident.py           # (mp) identity (ID) and the per-return formula, exact tests

# Route B
python3 -B research/external-contribution/scripts/vv6_top3.py 0,1,2 inf 30 45   # exact L3(45) = 441521100365 (about 2 minutes)
python3 -B research/external-contribution/scripts/b5_bb.py 0,1,2 inf 45 inf     # same value by branch-and-bound (under 1 second)
python3 -B research/external-contribution/scripts/vv6_boot_d.py          # [F] MIX-TOP and the delta-interval lines (about 3-5 minutes)
python3 -B research/external-contribution/scripts/vv6_boot_cov.py 0.001,0.01 7e-7,1e-6   # [F] MIX(i) coverage, two of the intervals (about 15-25 s each)
python3 -B research/external-contribution/scripts/vv6_boot1.py 0 1 2.654e36 6.2e-31,1e-30   # [F] worst single-row interval, row 0
python3 -B research/external-contribution/scripts/vv6_mindelta.py .work/ext7/vv6_cf_1M.json   # (mp) exact minima of delta(p,Tmax) below the thresholds
python3 -B research/external-contribution/scripts/vv6_orbit.py           # plateau value 2203247165 is a genuine backward orbit
python3 -B research/external-contribution/scripts/b4_mixfirst2.py 7e-7   # (mp) records of {kz}: first k = 111457 (MIX(ii))
python3 -B research/external-contribution/scripts/b5_nogo.py             # NOGO-1 and NOGO-2 examples
python3 -B research/external-contribution/scripts/v3_item2.py research/external-contribution/scripts/v3_ext7_swaps.json   # 64-swap words via CNT
python3 -B research/external-contribution/scripts/w2_lemmas.py 6000 7    # (mp) C1-C3 and CNT, exact tests

# Route C
python3 -B research/external-contribution/scripts/vv7_f3.py AB           # F3 parts A, B (about 1.5 minutes)
python3 -B research/external-contribution/scripts/vv7_f3.py C 23 300     # F3 part C, exhaustive for s <= 23
python3 -B research/external-contribution/scripts/vv7_rstar.py           # R*: window identity and split valuations
python3 -B research/external-contribution/scripts/vv7_psi.py             # PSI (corrected form), Kesten, (321) rotation, IET-k
python3 -B research/external-contribution/scripts/vv7_thr.py             # p0 tables for IET-k and ROT / K2-general
python3 -B research/external-contribution/scripts/vv7_h2gen.py 7 300     # H2-gen margin on random members
python3 -B research/external-contribution/scripts/vv8_loc.py             # LOC, MIN, PROP, R*-LOC, Knight-theta (about 1.5 minutes)
python3 -B research/external-contribution/scripts/vv8_rv.py              # integer Rauzy-Veech and Theorem OR (about 2.5 minutes)
python3 -B research/external-contribution/scripts/vv8_hier.py            # (mp) depth-d constants c_d and a_d
python3 -B research/external-contribution/scripts/vv11_rot.py            # C6: FACT H, ROT-1/2/3, Theorem ROT (exact tests)
python3 -B research/external-contribution/scripts/vv11_k3.py             # C6: Corollary K3, permutation list, (321) single-cycle criterion
python3 -B research/external-contribution/scripts/vv11_dual.py           # C6: D1-D3, Theorem DUAL, refined form

# Route E
python3 -B research/external-contribution/scripts/vv10_t1_equiv.py       # Identity 1.1 and EQUIV
python3 -B research/external-contribution/scripts/vv10_t2_bin.py 3000    # BIN, exhaustive for |<2,3> mod N| <= 3000
python3 -B research/external-contribution/scripts/vv10_t3_cov.py         # covariance and Christoffel rows (7, 1, 7)
python3 -B research/external-contribution/scripts/vv10_t4_exch.py 15     # exchange lemma, EX, HALF, AREA-2
python3 -B research/external-contribution/scripts/vv10_t5_area.py        # factorisation, #diff <= 2 A_k

# Pure row 2 (seconds unless stated)
python3 -B research/external-contribution/scripts/vb1_bo.py              # (mp) Kraft count, BO-G constants, BO-ALL tail: ceil count fails, refined count holds to W* = 1.9464993
python3 -B research/external-contribution/scripts/vb1_join.py            # (mp) BO-ALL cases join with no gap; 35401 words p <= 12: 0 integral
python3 -B research/external-contribution/scripts/vb1_lift.py            # lift / grid lemma, 0 violations; band entropy (numerical), about 25 s
python3 -B research/external-contribution/scripts/vb1_swap.py            # 3-swap counterexample Dsc = 200004/100003; Lemma SW2: 0 violations (about 15 s)
python3 -B research/external-contribution/scripts/vb1_sanity.py          # (mp) NF, M7, CX on 404 genuine cycles: 0 failures

# Segments
python3 -B research/external-contribution/scripts/vs3_constants.py       # (mp) m0(p), P*(m), m <= 94 via MIX(ii), SEG-B table (about 15 s)
python3 -B research/external-contribution/scripts/vs3_identities.py 600 7    # (mp) closed form, DIV, (3.1) on 750 genuine cycles, Lemma 0
python3 -B research/external-contribution/scripts/vs3_smallm.py 5        # (mp) Theorem SEG-5: 1,688,770 words, 0 integral (about 30 s)
python3 -B research/external-contribution/scripts/vs3_phantom.py 520     # (mp) phantom m = 521, p = 1908151184689, p/F = 0.0848 (about 15 s)

# Word side
python3 -B research/external-contribution/scripts/vw2_r1.py              # one-variable form, norms = +-Delta
python3 -B research/external-contribution/scripts/vw2_r2.py              # commutators, Theorem LS (290 tests, 0 failures)
python3 -B research/external-contribution/scripts/vw2_r3.py              # Fourier floor: min 1.000000; (17,27) bounds 19.724 / 15.157
python3 -B research/external-contribution/scripts/vw2_r4.py              # N3 table, saddle exponent 0.42743, margins -0.5726 / -0.0500
python3 -B research/external-contribution/scripts/vw2_calib.py           # (41,65): 20175648 words, max gcd 493609
python3 -B research/external-contribution/scripts/vw2_r5.py              # NOGO-DEN: exponents 0.9170, 0.8958, 0.9786; 21 neighbour pairs, gcd 1
python3 -B research/external-contribution/scripts/vw2_r6.py              # scaled systems: 16 cycles, none with k = 1
python3 -B research/external-contribution/scripts/vw2_r6b.py 1500 30000  # same 16 by trajectory search (about 16 s)
```

As the baseline repository's [docs/VERIFICATION_SCOPE.md](https://github.com/selectist377/A11-Induced-Collatz-Cycle-Analysis/blob/0b1aec3950a747afb68e513a028f582955ff6beb/docs/VERIFICATION_SCOPE.md) explains for the existing evidence, a passing script checks the stated finite claim and the stated identities. It does not check the surrounding written proof.

## 中文摘要

本目录是外部贡献，在 AI 辅助（Claude 智能体）下整理完成。各项结论均另由独立的复核运行（V2–V11，以及纯行 2、段和字一侧三篇笔记的 VB1、VS3、VW2）重新推导，并用各自编写的代码复算；未经同行评审，也没有任何形式化证明系统的验证。这里只给出部分排除结果，既不证明 Collatz 猜想，也不证明非平凡周期不存在。

主要结论：

- **完整返回数下界。** 引入边界计数引理 BAND，再加上"两次近极大返回迫使出现连分数收敛分数"这一 Legendre 型论证，把论文的 `p ≤ 26 / p ≤ 81` 推进到 `p ≤ 33`（`2^32`）和 `p ≤ 90`（依赖 Bařina 的 `2^71`）。该方法在 `34 / 91` 处停止，原因已精确说明。注意 `p` 不是文献中的局部极小数，不构成对 Hercher 结果的改进。
- **连分数间隙界。** 用严格整数算术计算 `log2 3` 的连分数，直到 `10^150510`，得到定理 G：`|D ln2 − Q ln3| > ln2/((a+2)Q)`；一致常数为 8.4712（已更正）。在此范围内不再需要 Laurent 界，第五、六扩展的有限端点表也不再需要；超出范围时可用 Rhin 界（二手引用）或论文中的 Laurent 界。
- **单行字族。** 只需一段长约 `0.049p + O(ln p)` 的不变段（第六扩展要求 `p/4`）；正增量不超过 26 / 68 / 420 个（行 0 / 1 / 2）的字对所有 `p` 均被排除。
- **三行混合、任意增量。** 本原字在 `T ≤ Tmax − 1` 时（对所有 `p`）以及 `δ ≥ 7e-7` 时均非整数；`p ≤ 22291` 的所有字均非整数。这部分依赖带外向安全系数的浮点自举，尚待区间算术复算。
- **结构化字族（任意 A11 块）。** 重复因子与局部高度、整数 Rauzy–Veech 归纳、任意深度的 Christoffel 层级；带幽灵弧的旋转诱导编码（定理 ROT）；`k ≤ 3` 的所有单圈整数区间交换编码（推论 K3）；一般 `k`-IET 的对偶权界（定理 DUAL）。C6 部分已由 V11 复核，但第 3 节及以后未完成，不作声明。
- **J 算术。** 交换子协变性解释了 Knight 机制，并给出不含 ell 的排除结果；单行 `T = Tmax` 缺口被精确归约为项数无界的 S-单位整除问题，但没有得到新的排除。
- **纯行 2（带状字）。** 正规形与模 7 二分；计数恒等式 CX；对任意增量，本原周期 `p < 10^150509` 的整数周期满足 `Dsc > 8.0512236 ln p − 35.928129`（定理 BO-G，只用定理 G(a)）；差异度 `Dsc ≤ 1 + 1433/1514 ≈ 1.9465` 的纯行 2 字对所有 `p` 均非整数（定理 BO-ALL，`p ≥ 10^150509` 时依赖 Rhin 界）。复核 VB1 发现原尾部论证有误并已修复。该类包含 Christoffel 字和离机械字至多两次相邻交换的字；"至多 19 次交换"的说法是错误的（三次交换即有反例）。
- **段（m-周期类比）。** 以单一字母的极大连续段计数，给出 Steiner / Simons–de Weger 型定理 SEG：长度为 `p` 的周期必须有多于约 `19.9 ln p` 个段；不依赖任何种子，至多 5 段的周期对所有 `p` 均不存在（精确检验 1,688,770 个字）。借助 MIX(ii)（其状态被继承）可排除至多 94 段。尺寸幻影说明仅用尺寸的改进无法超越 `ln p` 量级。
- **字一侧。** 单变量/数域形式（复核修正了一个指数项）、定理 LS（小于约 `K+1` 的 `Δ` 因子总可在同类重排中整除）、Fourier 下界（此类上界永远不小于 1）、字数指数 `0.42743`，以及 Syracuse 字上 gcd 界不成立的显式例子。这些说明为何字一侧的自然方法无法完成证明，并精确给出缺失引理（引理 W / GCD-theta）。

仍然开放：一般桥混合、`T = Tmax` 且 `δ` 极小的情形、满复杂度字、多项 S-单位整除问题，以及三条 Erdős 三进制型的逐点引理（ML2、段的双侧高度引理、引理 W）。
