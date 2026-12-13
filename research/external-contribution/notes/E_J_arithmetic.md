# Route E: arithmetic of the cycle numerators (window differences, commutators, binomial gcds)

**Status.** Every statement below is "Proved (independently re-checked)" by verifier run V10, with the corrections applied, unless it is marked as an assessment. Lemma BIN is a classical-type, elementary and effective argument. We do **not** claim it as new.

Section 6 is a **reduction, not an exclusion**. In general, route E gives no new exclusion for the residual words. Its value is threefold: it explains *why* the Knight / Christoffel mechanism works, it gives ell-free exclusions for low-complexity words, and it locates the exact arithmetic boundary.

## 0. Notation

A block is `B = (Q_B, D_B, J_B)` with map `F_B(z) = (3^Q z + J)/2^D`. Composition reads `J_(ST) = 3^(Q_T) J_S + 2^(D_S) J_T`.

For a cyclic word `w`:

- `Delta = 2^D - 3^Q > 0`, which is prime to 6;
- `W_i` is the numerator of the rotation that starts at `i`, and `m_i = W_i/Delta`;
- `vec(S) = (D_S, Q_S)`;
- `delta' = D - Q log2 3`;
- `h_S = 2^(D_S) - 3^(Q_S)`;
- `X_(Y,Z) = J_(YZ) - J_(ZY) = J_Z h_Y - J_Y h_Z`.

## 1. Pair conditions are (almost) the whole condition

**Identity 1.1.** Let `S = w[i,j)` with `(E,F) = vec(S)`. Then

```text
2^E (W_i - W_j) = (2^E - 3^F) W_i - Delta J_S .
```

**Lemma EQUIV.** Let `g_ij = gcd(Delta, 2^E - 3^F)` with `i != j`. Then

```text
Delta | (W_i - W_j)   <=>   (Delta / g_ij) | W .
```

The relation `2^E W_j = 3^F W_i + Delta J_S` shows that the condition does not depend on the base point.

**Size of g_ij.** If `det := |DF - EQ| = |Q lambda(S) + Q_S delta'|` is nonzero, then `g_ij < exp(1.0077 sqrt(det))` by Lemma BIN. **If `det = 0`**, then `g_ij` is the cyclotomic gcd, which can be as large as about `sqrt(Delta)`. This case can occur: distinct A11 blocks can have proportional vectors, e.g. `(Q,D) = (2,3)` and `(4,6)`.

**Consequences.**

- Proving that `Delta` does not divide `W_i - W_j` for a pair with `g_ij = 1` *is* proving non-integrality.
- Pairs are easier than `W` itself only through size, i.e. through R*-LOC.
- The cross relation `q_2 X_1 = q_1 X_2` suggested in C5 section 4.4 is a tautology. Its `Delta`-free form is strictly weaker than integrality.

## 2. Lemma BIN (gcd of {2,3}-binomials)

```text
LEMMA BIN.  Let N >= 1 divide 2^D - 3^Q and also 2^E - 3^F (or 2^a 3^b +- 1, via the lattice vector (a,-b)),
with det != 0 (then N is automatically prime to 6).  Then  N < exp(1.0077 sqrt(det)),
the exact constant being sqrt(4 ln2 ln3 / 3) = 1.0076375...
```

*Proof.* Consider the lattice `{(e,f) : 2^e == 3^f mod N}`. It contains both vectors, so its covolume divides `det`.

In the `(e ln2, f ln3)` plane, take the convex symmetric hexagon with vertices `(R,0), (R,R), (0,R), (-R,0), (-R,-R), (0,-R)`. In `(e,f)` coordinates its area is `3R^2/(ln2 ln3)`. Choose `R^2 = (4/3) ln2 ln3 det`. By Minkowski's theorem the hexagon then contains a nonzero lattice point.

That point gives a nonzero integer `2^|e| - 3^|f|` (same signs) or `2^|e| 3^|f| - 1` (opposite signs). Its modulus is `< e^R`, and it is divisible by `N`. QED

If `det = 0`, the classical formula `gcd(X^n - Y^n, X^m - Y^m) = X^((m,n)) - Y^((m,n))` gives the gcd exactly.

V10 tested all `N` with `|<2,3> mod N| <= 3000` exhaustively. The worst ratio `ln N / sqrt(det)` is `0.9454` (at `N = 23`).

This is the standard pigeonhole lower bound `|<2,3> mod N| >> (log N)^2`. The hexagon only sharpens the constant.

## 3. The metabelian mechanism (Knight's trick explained)

**Covariance.**

```text
X_(Y,YZ) = 2^(D_Y) X_(Y,Z),     X_(YZ,Z) = 3^(Q_Z) X_(Y,Z).
```

**Christoffel words.** Along the Christoffel tree `(Y,Z) -> (Y,YZ), (YZ,Z)`, which starts at the two letters `(x,y)`, we get `X_(Y,Z) = 2^a 3^b X_(x,y)`. For a **primitive** Christoffel word (`gcd(p,T) = 1`), the rotations `YZ` and `ZY` give

```text
gcd(Delta, W)  divides  the 6-free part of X_(x,y).
```

Non-integrality then follows if `X_(x,y) != 0` and `Delta` does not divide that 6-free part.

For the paper rows (letters `(a,0)` and `(a,1)`), `X_01 = 189`, `162` and `13,226,976`. Their 6-free parts are `7`, `1` and `7`.

This gives three-line proofs of the "Christoffel defect words: `gcd(Delta,W) | 7`" statement and of the two-letter / super-letter Christoffel theorems for arbitrary affine letters. These results apply Knight's mechanism; see the priority remarks in the README.

Powers of Christoffel words are **not** covered by this argument.

**Two-letter factorisation.** Let `S`, `S'` be words in two (super-)letters `x`, `y` with equal letter counts `(n0, n1)`. Then

```text
J_S - J_S' = X_(x,y) * P_(S,S'),
P = sum over the unit squares (a,b) between the two lattice paths of +- 2^(D_x a + D_y b) 3^(Q_x (n0-1-a) + Q_y (n1-1-b)).
```

The monomials are distinct if and only if `c_xy = |D_x Q_y - Q_x D_y| != 0`. For rows 0 and 1, `c = 2`; for row 2, `c = 5`.

**S-unit rank versus complexity.** Let `A_k` be the area between `w` and its rotation by `k`. Then `#{t : w[t] != w[t+k]} <= 2 A_k`. So few S-unit terms means few arcs, which means low complexity (`P_w(L) <= 2 A_k L` when `gcd(k,p) = 1`).

## 4. Exclusions from binomial and cyclotomic windows

**Exchange lemma.** If `vec A = vec B`, then

```text
J_(AMB) - J_(BMA) = (J_A - J_B)(3^(Q_(MA)) - 2^(D_(MA))).
```

**Theorem EX.** Suppose two rotations read `V.A.M.B` and `V.B.M.A`, with `A != B` and `vec A = vec B`. Then integral implies `(Delta/g) | (J_A - J_B)`, where `g = gcd(Delta, 2^E - 3^F)` and `(E,F) = vec(MA)`. The right-hand side is nonzero by injectivity.

If `det != 0`, the word is nonintegral when

```text
D - ell > log2|J_A - J_B| + 1.4538 sqrt(det).
```

**Theorem HALF.** If `w = M A M B`, then `Delta = (2^E - 3^F)(2^E + 3^F)`, and integral implies `(2^E + 3^F) | (J_A - J_B)`. Let `Gamma = max(J_A, J_B)/2^(D_A)`. The word is nonintegral whenever

```text
Gamma < 2^(D_M) (1 + 2^(lambda(MA))).
```

This is **ell-free**: it is valid for arbitrarily small `delta` and needs no repeat inside `A` or `B`.

**Theorem AREA-2.** Let the letters be two (super-)letters `x`, `y`, and suppose some rotation pair has area 2. Then `P = sigma(1 +- 2^e 3^(-f))`, and integral implies that `N = Delta/gcd(Delta, X_xy)` divides a `{2,3}`-binomial.

- **`det != 0` branch.** By BIN (general form), the word is nonintegral when `D ln2 - ell ln2 > ln|X_xy|_6 + 1.0077 sqrt(2 c_xy) p`. For the paper rows this condition reads:
  - row 0: `ell < 2.0926 p - 2.807`;
  - row 1: `ell < 2.0926 p`.

  For rows 0 and 1 it holds at the worst case `T = Tmax` for every `3 <= p <= 2e5`, and beyond that by Rhin.
- **`det = 0` branch.** The gcd is cyclotomic. With the trivial size step `Delta/(2^(gd) - 3^(gq)) >= 2^(gd) > |X_xy|_6`, where `g = (m,n) <= n/2`, this branch holds for **any** `delta`.

So "any delta" is literally true only for the `det = 0` branch.

**Novelty (assessment).** Sections 2 and 4 concern words whose pair polynomial has `O(1)` terms. By section 3 these are low-complexity words, which R* / ROT already exclude once `p` is large and `ell` is controlled. The gain is ell-freeness and uniformity in `p`.

## 5. The single-row T = Tmax gap as an S-unit problem (reduction, no exclusion)

For one row with 0/1 increases and any `k`, the words are two-letter words. So

```text
integral  =>  (Delta / gcd(Delta,7)) | P_(0k)  =>  (Delta / g_(0k)) | W
```

(with `1` in place of `7` for row 1). Here `P_(0k)` is a signed sum of `A_k` distinct monomials (the area polynomial of `w` against its `k`-rotation). The bound on `g_(0k)` needs `n0 k1 != n1 k0`; otherwise the gcd is cyclotomic.

The residual words escape ROT / R*, and by route B they have `p > 7.5e29`. For them every pair polynomial has at least `c p / log p` S-unit terms.

So the gap is exactly an S-unit divisibility problem with unboundedly many terms. By EQUIV it is equivalent to the original problem.

**Assessment, not a theorem.** Already three terms (Christoffel plus one swap) lead to `gcd(2^D - 3^Q, 1 +- u +- v)`, for which only ineffective, subspace-type results are known. These words are excluded by size (CNT, R*), not by arithmetic.
