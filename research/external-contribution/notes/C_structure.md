# Route C: repeated factors, local heights, and structured families of general A11 blocks

**Status.**

- **Proved and independently re-checked:**
  - window lemma and IET3 (V3);
  - J-injectivity, Theorem R, H2, K2, M_g-pert (V5);
  - C4's F3, R*, PSI, Kesten, IET-k, ROT/K2-general, H2-gen (V7);
  - C5, sections 1, 2.1-2.3 and 3 (V8).
- **Author-only:** Theorem OR-N, the plateau lemma and criteria 2.6 of C5. They are marked.
- **Proved and independently re-checked by V11 (C6, sections 1-2):** FACT H, ROT-1/2/3, Theorem ROT, Corollary K3 (corrected), D1-D3, Theorem DUAL and its refined form. **C6 section 3 onward is unfinished and is not claimed.**
- **Corrections:** the verifier corrections are applied throughout.

## 0. Notation

A block is `B = (Q_B, D_B, J_B)`, an arbitrary complete A11 return with any bridge; its map is `F_B(z) = (3^Q z + J)/2^D`. A word is composed left to right: `J_(ST) = 3^(Q_T) J_S + 2^(D_S) J_T`.

For blocks:

- `lambda_B = Q_B log2 3 - D_B`;
- `theta = log2 3 - 1 = 0.58496`;
- every block satisfies `-D_B < lambda_B < theta D_B` and `0 < g_B := J_B/2^(D_B) < 1/2` (V7 checked 93,300 blocks).

For the cyclic word `w` of `p` blocks:

- `Delta = 2^D - 3^Q > 0` and `eps = Delta/2^D`;
- `ell = log2(1/eps)` and `L0 = log2(p/2) + ell`;
- `m_k = W_k/Delta` is the cycle value at block `k`;
- `nu = -lambda(w) = log2(1/(1-eps))`;
- `psi(w) = max(0, max lambda(F))` over proper cyclic factors `F`.

Bounding `ell`: by Theorem G ([L_log_gap.md](L_log_gap.md)), `ell <= log2 Q + 21` for `Q < 10^150510`. Beyond that, `ell <= 13.3 log2 Q + 10` (Rhin) or the repository's Laurent bound. Using `p <= D/3` and `Q < D/log2 3`, this gives `L0 <= 2 log2 D + 17.8` in the first range.

## 1. Window lemma, injectivity, repeated factors

- **Window lemma** (V3). Suppose a factor `V` starts at positions `i != j`, with the rotations reading `V.S` and `V.S'`. Then `Delta (m_i - m_j) = 2^(D_V) (J_S - J_S')`.
- **2-adic J-injectivity** (V5). Distinct A11 block words with equal `(Q, D)` have distinct `J`. The first index where the exponent partial sums differ determines `v2(J - J')`.
- **Theorem R\*** (V7). Let `V` occur at two cyclic positions whose rotations are different words, and let `W*(V) = max` over splittings `V = V1.V2` of `Q_(V1) log2 3 + D_(V2)`. If `W*(V) >= log2(p/2) + psi(w) + ell`, then `Delta` does not divide `W`. No primitivity is needed.

  *Proof.* If the cycle is integral, then `m_i - m_j = 2^(D_V) t` with `t` a nonzero integer. After `V1` the difference is `3^(Q_V1) 2^(D_V2) t`. Both values are positive integers, so `y_max > 2^(W*)`. On the other hand, `y_max < p 2^psi/(2 eps)` because `g < 1/2`. QED
- **Root reduction.** `z^k` is integral if and only if `z` is. Moreover `|z|/eps_z <= p/eps_w`.

## 2. What psi measures

**Lemma PSI** (V7, corrected). Let `Disc = max |lambda(F) - |F| lambda(w)/p|` over cyclic factors. Then

```text
Disc - |lambda(w)| <= psi(w) <= Disc .
```

The author's lower bound used `2 log2(1/(1-eps))`, asserted to be `< 1`. That is false in general, since `|lambda(w)| = log2(1/(1-eps))` is unbounded. For example, `a^n b^n` with `a = (2;2,2,2)` and `b = (1;5)` has `psi = 0` but `Disc -> infinity`. So "psi bounded iff Disc bounded" holds only for families with `|lambda(w)| = O(1)`, e.g. `eps <= 1/2`.

**Type form.** `psi <= min_c sum_a |lambda_a - c| disc_a`.

**Finite Kesten lemma.** Take the rotation `x -> x + s` on `Z/p` and an arc of length `l`. Let `c` be the representative of `l s^(-1) mod p` of least absolute value. Then the discrepancy of the arc is `< |c|`.

**(321)-IET with `v2 = v1 + v3`.** This IET is induced by `x -> x + N3` on `Z/(N1 + N3)`. Under `2 -> 13` it becomes a Christoffel coding, so `psi < |lambda_1 - lambda_3|` and `P(L) <= 2L + 1`.

If all letters are contracting, then `psi = 0`.

## 3. Families excluded (C3, C4)

**IET3** (V3). Let `(321)`-codings carry letters 1, 2, 3 with `v2 = v1 + v3`. Integral implies `D <= 2 D_2 + Lb + Lg`, with explicit `Lb`, `Lg`. So only finitely many codings per letter triple can be integral, *provided neither window difference vanishes identically*. The proviso is needed; vanishing never occurs among 1,176,140 tested A11 letter pairs.

**IET3-F1** (V3). Letters `{1,3}` are a paper row's base block and a row block with `s` increases; letter 2 is any A11 block with `v2 = v1 + v3`. No coding is integral; the exceptional set is empty.

**F3** (V7). This is the `(321)`-coding with letter 2 = a paper row with `s` increases and letters 1, 3 = any A11 blocks. It is never integral.
- Rows 0, 1 are vacuous.
- Row 2 uses a fixed list of 43 contracting partners. The tail `s >= s0` is analytic: `max s0 = 20`, and there is no vanishing window.
- For `s <= 23` the search is exhaustive: 3,056 letter pairs, none integral.

**Theorem R / H2** (V5, corrected). These are depth-2 Christoffel hierarchies of the paper rows with 0/1 increases, any rotations and mixed rows. The exceptional set is empty, using the sharper bound `psi <= 1.1699 + |u - v|`. The box was enlarged to `M <= 40`, `p <= 99`: 10,479,786 sets, 1,344 words checked, 0 integral. The non-primitive gap is repaired.

**K2** (V5, corrected). Block vectors follow a Christoffel word in two classes, with mechanical labels. Integral words are excluded for `p > p0`, and the six finite lists are empty. The tail `6.5e10 <= Q <~ 3.5e12` needs the longer CF table; it is now covered by Theorem G.

**M_g-pert** (V5, corrected). If the row word differs from a `p'`-periodic word in at most `s` positions and `5(floor(p/(2s)) - 1) >= log2(21p/64) + ell`, the word is nonintegral. The corollary threshold is `s <= p/(2 ceil(1 + X))`, not `p/(2(1+X))`.

**IET-k** (V7). Let `T` be a single-cycle integer `k`-IET with any permutation, any lengths and A11 labels.
- `P_w(L) <= (k-1) L + 1`.
- Injective labels make `w` primitive.
- `w` is nonintegral if `wmin(L_k) >= L0 + psi`, where `L_k = ceil((p-1)/(k-1)) - 1`.
- The `p0` tables computed with `ell = 36.524` are valid only for `Q < 6.547e10`. For larger `Q`, use `ellG(p) = log2(p qmax) + 11.78` (valid for `Q < 1.27e200`) or Theorem G.

**ROT / K2-general** (V7, corrected). For rotation codings of block types with labels:
- `P_w(L) <= P_tau(L) prod_a C_a(L)`;
- `psi < min_c sum_a |lambda_a - c| |c_a|`.

For Sturmian types with Sturmian labels, `p0 = 5833` (`dmin = 3`, `Psi <= 2`) with `ell = 36.524`. With `ellG` and `qmax <= 1e6`, `p0 = 513` (`dmin = 8`), `9262` (`dmin = 3`), and for `dmin = 5` it is `1729` when `Psi <= 2` but **`2198` when `Psi = 3`**.

**H2-gen** (V7). Depth-2 hierarchies over any finite alphabet satisfy `R* - psi >= 0.04 D - 2 beta_A - c_A`. Uniformly, `D >= 184 dmax + 50 log2 D + 230` implies nonintegral, for `Q < 1.27e200` (Theorem G beyond). The explicit `D0` values are 1296 (rows 0, 1, 2 with `t <= 1`), 1260 (all blocks with `D <= 6`) and 1637 (`D <= 8`).

## 4. Local heights (C5 section 1; V8)

Let `h_k = max lambda` over cyclic factors ending at `k`.

```text
LEMMA LOC.   m_k < p 2^(h_k) / (2 eps).
LEMMA MIN.   A minimiser a* of the prefix sums of lambda has h_(a*) = 0.
LEMMA PROP.  h_(a+t) <= h_a + Psi(w[a, a+t)),  with Psi(X) <= theta D_X.
THEOREM R*-LOC.  If V occurs at cyclic positions i != j (w primitive) and for some split V = V1.V2
        D_V + lambda(V1) >= L0 + max(h_(i+|V1|), h_(j+|V1|)),   then Delta does not divide W.
```

R*-LOC dominates R*.

**Psi-free long-repeat lemma.** In an integral cycle, every factor repeated at two inequivalent positions satisfies

```text
D_V < L0 + theta (D - D_V),   i.e.   D_V < 0.369 D + 0.631 L0 .
```

**Knight-theta.** For a Christoffel arrangement of two arbitrary words `Y`, `Z`, integral implies `D - D_Y - D_Z < theta (D_Y + D_Z) + L0`.

**Height profile.** For every `H`, `#{k : h_k <= H} <= P*(H + L0)`.

## 5. Integer Rauzy-Veech induction and hierarchies (C5 sections 2-3)

**Integer Rauzy-Veech** (V8). Every single-cycle integer IET coding is S-adic, `w = sigma_1 ... sigma_N(a*)` with elementary substitutions and `N <= p - 1`. At equal lengths ("ties") two letters merge, and the single cycle is preserved.

**Theorem OR** (V8). Let `Phi_n(a) = lambda(R_n(a)) - mu |R_n(a)|`. Then

```text
Disc <= sum_n (|Phi_(n-1)(u_n)| + |Phi_(n-1)(v_n)|)
psi  <= sum_n (Phi_(n-1)(u_n)^+ + Phi_(n-1)(v_n)^+)
```

The Zorich-run form also holds. For `k = 2`, `Disc <= 9 |lambda_1 - lambda_2|`.

**Author-only (not checked by V8):** Theorem OR-N (time-scale truncation), the plateau lemma (a Zorich run with partial quotient `c >= 3` pays for itself), and the non-integrality criteria 2.6(a)-(e).

**Empirical, not proved:** `psi` grows like `p^0.37 / p^0.72 / p^0.88` for `k = 4 / 5 / 6`.

**Depth-d Christoffel hierarchies** (V8). Leaves are any A11 blocks; each internal node is any rotation of a Christoffel arrangement of its two children; there is no balance hypothesis.

Define the height potential `G(S) = max(0, sup(D_V - Psi(S[0,j))))` over repeats `V` at positions `i < j` in `S`.

- **Super-level repeat lemma.** `G(S) >= 0.2075 D_S - 2.2075 M`.
- **Induction.** `c_0 = 1`, `c_1 = 0.01543`, `c_2 = 1.914e-5`, `c_3 = 2.94e-11`, with `c_d ~ c_(d-1)^2/12.45`.
- **Theorem 3.4.** `G(U) >= a_d D - dmax`, where `a_d = theta/((1 + theta/c_d)^(2d) - 1)` and `log10 a_d = -3.41, -18.17, -62.02, -175.6, -452.0` for `d = 1..5`. So `a_d D - dmax >= L0` implies nonintegral.
- **Corollary 3.6.** Any depth `d` with `9.7 d 2^d + log2(dmax + 2 log2 D + 18) + 1 <= log2 D` is excluded, i.e. depth up to about `log2 log2 D`.

The constants are astronomically weak but uniform in the leaves.

**Limitation (proved).** With `(1,1)` nodes, every word of length `<= 2^d` is a depth-`d` hierarchy. So no depth-free statement is possible, and `C_d >= 2^d dmin/dmax` is forced.

## 6. Rotation-induced codings and dual weights (C6, sections 1-2)

**Status.** Proved and independently re-checked by V11, with the corrections below applied.

- V11 re-derived the proofs. It ran its own exact tests: 1,600 rotation codings with ghosts; 4 x 700 instances of `(321)`, CAB, BCA and `k = 2`; 1,500 random integer IETs with `k = 3..6`. There were 0 failures.
- Exact integrality checks with `p <= 70` found 0 integral words.
- **The later sections of C6 (section 3 onward) are unfinished and are not claimed here.**

Notation: `c_r = ((1+theta)^(r+1) - 1)/theta`. The values are `c_2 = 5.0971`, `c_3 = 9.0787`, `c_4 = 15.3893`, `c_5 = 25.392`, `c_6 = 41.245`, `c_7 = 66.37`.

**FACT H.** Let `a*` minimise the prefix sums of `lambda`, and let `W(u) = lambda(w[a*, a*+u))`. Then

```text
h_(a*+u) = W(u) - min_{0<=t<=u} W(t),    W(u) >= -nu   (0 <= u <= p),    h_(a*+u) <= theta D(w[a*, a*+u)).
```

FACT H extends to the rotation line with ghost letters: ghosts have `lambda = D = 0`, and a factor of length `< M` that contains all `p` letters has `lambda = -nu < 0`. The bound `W >= -nu` cannot be improved to `W >= 0`: `W` dips below 0 in almost all tested codings.

**Lemmas ROT-1, ROT-2, ROT-3.**

- **ROT-1 (dual shift).** With `q = s^(-1) mod M`, `R^q(x) = x + 1`. The coding satisfies `w_rot[t+q] != w_rot[t]` at exactly `r'` times.
- **ROT-2 (discrete Denjoy-Koksma).** `|sum_(i<q) f(y + is) - q avg f| <= Var(f)`. The proof as written uses the representative `1 <= q < M`; other representatives follow by removing full periods.
- **ROT-3 (partner height).** On a stretch, the partner at distance `q` has height `<= theta s + 2 Var`, or `<= theta s` in the wrap case.

**Theorem ROT.** Take the rotation `x -> x+s` on `Z/M`, cut into `r` arcs labelled by A11 blocks or ghosts. Let `w` be the first-return coding to the non-ghost points, assumed **primitive** and with `Delta > 0`. Let `r'` be the number of label changes and `Var` the total variation of `lambda` around the circle. Then

```text
integral  =>  D(w) < c_(r') (L0 + 2 Var + dmax).
```

*Proof outline.* The `<= r'` defect times cut the line from `a*` into `<= r' + 1` stretches. On each stretch the factor `V` recurs at the IET positions of `x` and `x+1`, with `|V| < p` by primitivity. R*-LOC (with `V1` empty), FACT H and ROT-3 bound each stretch by `theta s_i + L0 + 2 Var`. The recursion `s_(i+1) < (1+theta) s_i + c` then gives `c_(r')`.

**Corollary K3** (`w` primitive, `Delta > 0`). Let `w` be a single-cycle integer `k`-IET coding with `k <= 3`, with any lengths and any A11 letters.

- The irreducible permutations are BA (`k = 2`) and BCA, CAB, CBA (`k = 3`). This list is complete: reducible permutations have no single-cycle instances.
- BA, BCA and CAB codings are rotations of `Z/p`.
- CBA = `(321)` is the ghost-deleted coding of `x -> x + (n2+n3)` on `Z/(p+n2)`. It is single-cycle if and only if `gcd(n1+n2, n2+n3) = 1`.

For `(321)` the sharp bound `Var < (4 + 2 theta) dmax` gives `2 Var + dmax < 11.34 dmax`. Hence:

```text
D >= c_4 (L0 + 11.34 dmax)  =>  nonintegral;
for Q < 10^150510 (L0 <= 2 log2 D + 17.8):  D >= 15.39 (2 log2 D + 17.8 + 11.34 dmax) suffices;
uniformly (also in the Rhin regime):        D >= 200 dmax + 31 log2 D + 274 suffices.
```

The other cases have smaller constants: `c_3 (5 + 4 theta) = 66.6` for CAB / BCA, and `37.4` for `k = 2`.

For each finite alphabet the exceptions are finitely many and decidable.

*Correction.* The author's chain used `Var < 6 dmax`, i.e. `13 dmax`. It does **not** imply the uniform form, because `13 c_4 = 200.06 > 200`; the sharp `(321)` bound repairs this (`c_4 * 11.34 = 174.5`). The intermediate form with `2 log2 D + 17.8` is valid only for `Q < 10^150510`.

**Theorem DUAL (A/B).** Take a general primitive single-cycle integer `k`-IET coding with `Delta > 0`.

- **D1.** The chains `A_j` partition the times.
- **D2.** The dual weights `delta_j = lambda(w[t, t + rho_j))` are constant along each chain.
- **D3.** The induced map respects the chains.

Then

```text
integral  =>  D(w) < c_k (L0 + min(A*, B*) + dmax),
A* = max_j (delta_j + nu)^+,   B* = max_j (-delta_j)^+ .
```

The `+nu` on the A side is needed.

There is also a refined form in terms of deep local minima read in space. It has at most `4k - 2` cuts, and its exponent `(1+theta)^(4k+1)` can be improved to `(1+theta)^(4k)`.

## 7. Profile of an escaping word and limits

By R*-LOC, an integral cycle must have full complexity at weight scale `~ L0 + h`. Concretely, the `p` windows of 2-weight `R0 = L0 + psi` starting at the `p` positions must be pairwise distinct. So `P_w(L) = p` at `L = ceil(R0/dmin)`, which is about `(2 log2 p + psi)/dmin`.

Such de Bruijn-like words are out of reach of every theorem above. A counting argument cannot exclude them either: the full A11 alphabet has counting exponent `alpha0 = 1`, the same wall as route B.

Also open: a for-all-`p` theorem for generic `k`-IETs with `k >= 4`, and hierarchies of depth between about `log log D` and `log D`.
