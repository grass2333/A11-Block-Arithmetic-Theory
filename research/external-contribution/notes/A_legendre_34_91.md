# Route A: from 27/82 to 34/91 complete returns (Lemma BAND and a Legendre chain)

**Status.** Proved, and the proof was re-derived independently (verifier runs V8 and V9). The two verification bounds are used as computational inputs exactly as in the repository: the completed local descent computation below `2^32`, and Bařina's published verification below `2^71` (external, not rerun). Part of the argument is computer-assisted (finite certificates, listed below). This is not a formal proof-kernel verification.

**Baseline.** Repository Theorem `thm:mainfinite` ([paper/main_en.tex](https://github.com/selectist377/A11-Induced-Collatz-Cycle-Analysis/blob/0b1aec3950a747afb68e513a028f582955ff6beb/paper/main_en.tex) in the baseline repository A11-Induced-Collatz-Cycle-Analysis): no nontrivial cycle has `1 <= p <= 26` complete A11 returns (with `2^32`), or `1 <= p <= 81` (with `2^71`). The addendum's `paper/main_en.tex` is identical to the repository paper, so this baseline is in the repository itself.

**Result.**

```text
THEOREM A4-1.  A nontrivial positive integer Collatz cycle has
   >= 34 complete A11 returns   (using the local verification below 2^32),
   >= 91 complete A11 returns   (using Barina's verification below 2^71, external).
```

`p` counts complete A11 returns. It is not the number of ordinary local minima used in the literature, so `p >= 91` is **not** an improvement on Hercher's bound (see the paper's eq. `counts`).

## 0. Notation (as in the paper)

- `z = u+1 = 2^(l+1) q` with `q` odd. Write `x = log2 z`, `lam = log2 3`, `b = 12/5`.
- Return `i` has run `l_i`, bridge `(k_i1..k_ir_i)`, and `s_i = sum_j k_ij`. Then `Q_i = l_i + r_i`, `D_i = l_i + s_i`, and `E_i = s_i - 2 r_i >= 0`.
- Cycle totals are `Q, D`, with `delta = D ln2 - Q ln3 > 0` and `E = sum E_i`.
- Paper Lemma `affine`: `z' = 3^Q z / 2^D + B` with `0 < B < 2`. Equivalently, the chain identity `2^(s+l') q' = 3^(l+r) q + H` holds with `0 < H < 2^s`, `H` odd.
- `f(z) = 2/(z-2)`, `C_p(x) = 1 + x + ... + x^(p-1)`, and `S_m = lam + ... + lam^m`.
- `N` is the verification bound (`2^32` or `2^71`). Every boundary satisfies `z_i >= N`.

Paper inputs used:

- (a) the gap identity `delta = sum -ln(1 - B_i/z_(i+1)) < sum_i f(z_(i+1))`;
- (b) eq. `ellidentity`: `sum l_i = (2-lam)Q - delta/ln2 + E`, with `l_i <= x_i - 1`;
- (c) Prop. `shifted`: `x_(i+1) - b <= lam (x_i - b)` for `z_i >= N >= 2^30`;
- Lemma `farey`: on the Stern-Brocot record interval of an upper record `c/d > lam`, i.e. for `Q in [d, d_next - 1]`, `delta >= g := (c - d lam) ln2`.

## 1. Lemma BAND (counting boundaries near N)

```text
LEMMA BAND.  Integer cycle with p <= P returns, all z_i >= N >= 2^30, delta >= g.  For M > N let
   n_s = #{i : z_i <= M},  m = p - n_s.  Then
   (i)  n_s > v(M) := (g - p f(M)) / (f(N) - f(M));
   (ii) (2-lam) Q - P f(N)/ln2  <=  n_s (log2 M - 1) + (log2 M - b) S_m + (b-1) m.
```

*Proof.* (i): by (a), `delta < n_s f(N) + m f(M)`, since `f` is decreasing.

(ii): the left side is (b) together with `delta < P f(N)`. On the right, each small boundary contributes `l_i <= log2 M - 1`. When `n_s >= 1`, every big boundary lies in a maximal cyclic block that follows a small one. By (c), the `j`-th element of such a block has `x - b <= lam^j (log2 M - b)`. A block of length `m'` therefore gives at most `(log2 M - b) S_m' + (b-1) m'`, and since `S` is superadditive, a single block of length `m` is the worst case.

The right side increases when a small boundary is replaced by a big one, and `v(M)` decreases in `p`. So `p = P` with `n_s = floor(v(M)) + 1` is the worst case. The slack increases in `Q` and in `g`, so checking `(Q,g) = (d, g_record)` covers the whole Farey interval. QED

The certificate combines BAND with the paper's height and sharp-height witnesses on all 207 Stern-Brocot record intervals up to `Q = 4.08e40`. Beyond that:

- for `Q < 10^150510.9`, the tail uses Theorem G(a) of [L_log_gap.md](L_log_gap.md);
- for larger `Q`, it uses Rhin's bound (literature) or, equally well, the repository's Laurent specialisation (the margin there is enormous).

With these, every `P <= 32` (`2^32`) and every `P <= 89` (`2^71`) is excluded (Theorem A3-1, `>= 33 / >= 90` returns). V8 re-ran this certificate in 150-digit interval arithmetic (own Stern-Brocot walk, every record certified).

**Size-only phantom (limit of all size arguments).** For `P = 33` the only open record is `(D,Q) = (630138897, 397573379)`, with `g = 1.05843e-10`. For `P = 90` it is `(325919355854421968365, 205632218873398596256)`, with `g = 8.9008e-23`.

Both records admit a "phantom" orbit that satisfies every size constraint (a), (b), (c), together with `z >= N`. It has a minimum `z_0 in [N, 2/g + 2]`, followed by a maximal climb `x_k = b + lam^k (x_0 - b)` and then one drop. So no argument that uses only (a)-(c) can pass `33/90`. The next step must use arithmetic.

## 2. Exact budget identity

Put `L_j := b + lam (x_j - b) - x_(j+1)`. Prop. `shifted` says exactly that `L_j >= 0`. For every cyclic starting index, the following identity holds:

```text
(ID)  sum_{j=0}^{p-2} C_{p-1-j}(lam) L_j + sum_{i<p} log2 q_i + E
         = R(x_0) := C_p(lam)(x_0 - b) + (b-1) p - (2-lam) Q + delta/ln2 .
```

*Proof.* Telescoping gives `x_i - b = lam^i (x_0 - b) - sum_{j<i} lam^(i-1-j) L_j`. Sum this over `i`, and use `sum x_i = sum l_i + p + sum log2 q_i` together with (b). QED

All three terms on the left are `>= 0`.

Per-return formula (from Lemma `affine`):

```text
L_j = (lam-1) log2 q_j + (2-lam) r_j + E_j - k0 - eps_j,   0 <= eps_j < 2/((z_{j+1} - 2) ln2),
k0 := (lam-1)(b-1) = 0.818948,   c0 := k0 - (2-lam) = 0.403910 .
```

Hence `L_j >= (lam-1) log2 q_j - c0 - eps` (since `r_j >= 1`), and `L_j >= (2-lam) r_j + E_j - k0 - eps`.

**Window for the minimum.** Index the cycle from its minimum `z_0 = Z`. For `M > N`, let `nmax(M)` be the largest `n` for which the right side of BAND (ii) is still `>=` the left side (that right side is non-increasing in `n`). Suppose moreover that

```text
P f(M) <= g          (this excludes the case n_s = 0: then delta < P f(M) <= g, a contradiction).
```

Then `n_s(M) <= nmax(M)`, and `g <= delta < nmax f(Z) + (P - nmax) f(M)`. Therefore

```text
log2 Z <= Xmax := min over admissible M of log2( 2 nmax / (g - (P - nmax) f(M)) + 2 ).
```

## 3. Lemma LEG-0 (one return and a convergent)

```text
LEMMA LEG-0.  Let a complete return z = 2^(l+1) q -> z' = 2^(l'+1) q' have bridge (r, s, H); put
   e = s + l',  alpha = 3^(l+r)/2^e,  T = l' - log2 q.  Then
      0 < q'/q - alpha = H/(2^e q) < 2^(-T)/q^2,      q (2^e q' - 3^(l+r) q) = q H < 2^(e-T).
   If T >= 1, write q = g k, q' = g p' with gcd(p',k) = 1 (g, k odd).  Then p'/k is a convergent of alpha
   (for rational alpha: of one of its two continued-fraction expansions), and
      g^2 k (2^e p' - 3^(l+r) k) = q H < 2^(e-T).
```

*Proof.* `2^e q' = 3^(l+r) q + H` with `0 < H < 2^s = 2^(e-l') <= 2^(e-T)/q`. Then `|alpha - p'/k| < 2^(-T)/(g^2 k^2) <= 1/(2k^2)`, so Legendre's theorem applies. For rational `alpha`, the usual proof yields a convergent of the canonical expansion or the one extra convergent of `[a_0; ..., a_n - 1, 1]`. QED

## 4. Lemma LEG-1 (the budget forces T)

```text
LEMMA LEG-1.  Cycle with p = P >= 3 returns indexed from the minimum, all z >= N, delta < P f(N),
   Q >= d, x_0 <= Xmax.  With K2 := (lam-1) C_{P-2} + 1:
      l_1 - log2 q_0 >= Tmin := lam Xmax + b(1-lam) - 1 - R(Xmax)/K2 - (c0 + eps)(C_{P-2} + C_{P-1} - K2)/K2 .
```

*Proof.* (ID) gives `C_{P-1} L_0 + C_{P-2} L_1 + a_0 + a_1 <= R(x_0)`, where `a_i = log2 q_i`.

1. Insert `L_1 >= (lam-1) a_1 - c0 - eps` and solve for `a_1`.
2. Substitute into `l_1 - a_0 = lam x_0 + b(1-lam) - L_0 - 1 - a_1 - a_0`.
3. The coefficient of `L_0` is `C_{P-2}/K2 > 0`, so `L_0` may be replaced by its lower bound `(lam-1) a_0 - c0 - eps`.
4. After this substitution the coefficient of `a_0` is exactly `0`, because `C_{P-1} = 1 + lam C_{P-2}`.
5. The coefficient of `x_0` is `lam - C_P/K2 < 0`, so `x_0 = Xmax` is the worst case. QED

The same inequalities bound `log2 q_0`, `r_0`, `E_0`, `l_0 <= Xmax - 1` and `l_1 <= lam Xmax + b(1-lam) - 1`. This gives finite ranges for `Q_0 = l_0 + r_0` and `e = s_0 + l_1`.

## 5. The finite Legendre-chain certificate

For each `(Q_0, e)` in the ranges:

1. List every convergent `p'/k` of `3^(Q_0)/2^e` (both expansions) with odd `k <= 2^A`.
2. For each, list every odd `g` with `g k <= 2^A` and `g^2 k (2^e p' - 3^(Q_0) k) < 2^(e - floor(Tmin))`.

Each surviving `q_0 = g k` and each `l_0` with `z_0 = 2^(l_0+1) q_0 in [N, 2^Xmax]` is then followed along its true orbit in exact integers. The necessary condition `Phi_2 = C_{P-1} L_0 + C_{P-2} L_1 + log2(q_0 q_1 q_2) + E_0 + E_1 <= R(x_0)` is tested.

| case | Xmax | Tmin | ranges | CF problems | outcome |
|---|---|---|---|---|---|
| `2^32`, `P = 33` | `34.70113` (V9; author `34.7087`) | `16.4706` (V9; author `16.450`) | `Q_0 in [2,65]`, `e in [18,116]` | 6,336 | **zero** candidates (still zero with the test exponent `t = 14` or with `2^A = 2^24`) |
| `2^71`, `P = 90` | `75.25042` | `16.1838` | `Q_0 in [2,164]`, `e in [18,296]` | 45,477 | 8 tuples, 6 `(q_0,Q_0)` pairs, 5 distinct `q_0`, 20 starts `z_0`; every start violates the budget after 1 return (8 starts) or 2 returns (12 starts); smallest margin 1.13 bits |

The five candidates are `q_0 in {245, 1019189, 3057567, 200516677721090443, 385994189369259985}`.

The enumeration and the orbits use exact integers. The real-valued thresholds were computed in interval arithmetic (V9) or at 60 digits, with every floored quantity at least 0.02 away from an integer (author).

Brute-force validation (V9) covered all `z_0 = 0 mod 4` in `[2^12, 2^21)` and all `z_0 = 2^(l_0+1) q_0` with `q_0 < 2^13`, `l_0 <= 45`. The generator found every pair with `T >= 1`: 0 misses.

Together with Theorem A3-1, this proves Theorem A4-1. V8 and V9 independently confirmed, in "list all" mode, that exactly one record interval is open at `P = 33` (`2^32`) and exactly one at `P = 90` (`2^71`).

## 6. Why the method stops at 34 / 91

At `P = 34` (`2^32`) two intervals are open: `Q = 171928773` and `Q = 397573379`. At `P = 91` (`2^71`) the open intervals are `Q ~ 7.769e19` and `Q ~ 2.056e20`.

For these, LEG-1 gives a negative `Tmin` (`-52.0`, `-24.6`; `-135.8`, `-64.2`), so no convergent is forced.

Up to `O(lam^-P)`, the method depends only on the relative budget `beta = (R(Xmax)/C_P)/(x_0 - b)`. The two-step chain needs `beta < (lam-1)/lam = 0.369` (at `P = 33/90`, `beta` is `0.25/0.32`). The new phantoms have `beta = 0.55 - 0.83`.

A deeper multi-step chain is plausible but needs about 5-18 further steps, with backward reconstruction (heuristic estimate, not proved).

A `P`-independent lemma of the form "k near-maximal returns force `z_0 >= 2^(ck)`" is not available. By Terras' bijection, every finite pattern of returns is realised by some `z_0 < 2^(D^(k))`.

What *is* `P`-independent: LEG-0, and LEG-1. Together they exclude any record interval whose budget satisfies `Bud <~ 0.369 Xmax - 1.1`, at any verification bound `N`.

## 7. Dependencies and corrections applied

- **Paper:** Lemma `affine`, Lemma `gaps`, eq. `ellidentity`, Prop. `shifted`, Lemma `farey`.
- **Classical:** Legendre's theorem.
- **Verification bounds:** `2^32` (repository), `2^71` (Bařina, external).
- **Tail:** Theorem G(a) for `Q < 10^150510.9`; Rhin's bound or the repository's Laurent specialisation beyond.
- **Not used:** Laurent below `10^150510`, the memory theorem, Baker-type bounds.

Corrections from V9 are already applied above:

- the constants `c0 = 0.403910` and `k0 = 0.818948` (the author printed `0.40378`, `0.81882`);
- the condition `P f(M) <= g` in the window (it holds at the `M` actually used: at `P = 33`, `log2 M ~ 40.77` gives `33 f(M) ~ 3.5e-11 < 1.06e-10`);
- the candidate count for `P = 90` (5 distinct `q_0`, not 6).
