# The word side: Delta | C_w as a statement about the word, and why it resists

**Status.** This note contains reformulations, two small theorems (LS and the Fourier floor), exact computations, explicit counterexamples to natural strengthenings, and one open lemma. It excludes no new words. Everything marked "proved" or "computed" was re-derived and re-computed independently by verifier run VW2, with the corrections listed in the text applied. Statements marked **heuristic** are not used in any proof. The search results of section 7 are complete only within the stated search ranges.

## 0. Setting

Words are cyclic words over the letters `(r, t)`, row `r in {0, 1, 2}`, `t >= 0`, of [B_mixed_rows.md](B_mixed_rows.md): `q = q_r + t`, `d = d_r + t`, `J = J_r 2^t`, `(q_r, d_r, J_r) = (3,5,7), (3,5,6), (8,13,2016)`. We call them **three-row words**. With `Q = sum q`, `D = sum d`, `Delta = 2^D - 3^Q`,

```text
y_0 = C_w/Delta,      C_w = sum_k J_k 2^(D_<k) 3^(Q_>k),
```

so the word is integral iff `Delta | C_w`. The letter `(r, t)` factors as `B_r o U^t` with `U(y) = 3y/2` (no `J`) and `B_r(y) = (3^(q_r) y + J_r)/2^(d_r)`: every three-row cycle is a cyclic word over `{U, B0, B1, B2}` containing a `B`. The commutators `X_(Y,Z) = J_Z h_Y - J_Y h_Z` (`h = 2^d - 3^q`, as in [E_J_arithmetic.md](E_J_arithmetic.md)) are

```text
X_(U,B0) = -7,  X_(U,B1) = -6,  X_(U,B2) = -2016,  X_(B0,B1) = -5,  X_(B0,B2) = -1337 = -7*191,  X_(B1,B2) = 294 = 2*3*7^2.
```

## 1. One-variable and number-field form (proved; VW2, with a corrected formula)

Assume `gcd(Q, D) = 1` and choose integers `x, y` with `xQ + yD = 1`. In `(Z/Delta)^*` the element `T := 2^x 3^y` satisfies `T^Q = 2` and `T^D = 3` (because `3^Q == 2^D`). Write `j = (7, 1, 7)` for the 6-free parts of `J_r` and `(v2, v3)(J_r) = (0,0), (1,1), (5,2)`.

```text
R1.  C_w == sum_k j_(r_k) T^(e_k)  (mod Delta),
     e_k = Q (D_<k + t_k + v2(J_(r_k))) + D (Q_>k + v3(J_(r_k)))
         = DQ + lambda_k + Q t_k + c_r,      lambda_k = Q D_<k - D Q_<=k,   c_r = Q v2(J_r) + D v3(J_r).
     The exponents e_k are pairwise distinct.
```

*Correction (VW2).* The source report omitted the term `Q t_k` in the second line. The identity with `Q t_k` was verified exactly on 1,814 random words (`p <= 40`, both signs of `Delta`). Distinctness: `A_k = D_<k + t_k + v2` satisfies `D_<k <= A_k < D_<k + d_k` (since `t + v2 < d`), so the `A_k` increase strictly in `[0, D)`, and equal exponents would need a difference in `Z(D, -Q)`.

*Number field.* Let `theta = 2^(1/Q)` and `O = Z[1/6][theta]`. Since `X^Q - 2` is Eisenstein and `gcd(D, Q) = 1`, `N(theta^D - 3) = (-1)^(Q+1) Delta`, and `O/(theta^D - 3) = Z/Delta` with `theta -> T`. Hence

```text
integral  <=>  (theta^D - 3) | F_w(theta) in O,     F_w(z) = sum_k j_(r_k) z^(e_k).
```

`N(theta^D - 3) = ±Delta` was checked by exact determinants for `(Q, D) = (3,5), (5,8), (7,11), (12,19), (17,27), (29,46), (41,65)`. Since `F_w(theta) > 0` at the real place, `0 < |N(F_w(theta))| < Delta` implies non-integrality (the norm criterion).

*Size of the norm (heuristic, with measured values).* For generic words the norm is far larger than `Delta`. The 6-free part of `N(F_w(theta))`, measured exactly on random words (`vw2_r1.py`), has `log2` equal to 60-69 at `(17,27)` (`log2 Delta = 22.3`), 162-187 at `(41,65)` (`58.5`) and 489-600 at `(94,149)` (`142.3`). One sampled word at `(17,27)` had `log2 |N| = 8.4 < log2 Delta` and is therefore excluded by the norm criterion. The source report's estimate `log|N| ~ (Q/2) log p` was too small by a factor of about 2.5-3, because the normalised terms have modulus about `e^(phi_k)` (the log-walk), not 1 (VW2). The conclusion stands and is strengthened: the norm criterion works only for low-complexity words.

## 2. Theorem LS: every small divisor of Delta is locally solvable (proved; VW2)

```text
THEOREM LS.  Let w be a linear three-row word with sites i_1 < ... < i_K, i_(j+1) >= i_j + 2,
w[i_j] != w[i_j + 1].  For S subset of the sites, let w_S be w with those adjacent pairs swapped.
 (i)   w_S has the same letter multiset, hence the same (Q, D) and Delta.
 (ii)  C_(w_S) = C_w - sum_{j in S} u_j X_j,  u_j = 2^(D(w[0, i_j))) 3^(Q(w[i_j + 2, p))),  X_j = X_(w[i_j], w[i_j + 1]).
 (iii) If M | Delta and gcd(X_j, M) = 1 for all j, then |{C_(w_S) mod M : S}| >= min(M, K + 1).
       In particular, if M <= K + 1, some w_S has M | C_(w_S).
```

*Proof.* (ii) A pair `xy` with prefix exponent `a` and suffix exponent `b` contributes `2^a 3^b (J_x 3^(q_y) + J_y 2^(d_x))`; swapped, `2^a 3^b (J_y 3^(q_x) + J_x 2^(d_y))`; the difference is `2^a 3^b X_(x,y)`. Disjoint sites do not change each other's `a, b`. (iii) The `u_j` are units mod `M` because `gcd(Delta, 6) = 1`. If `A + {0, b} = A` with `b` a unit mod `M`, then `A` is invariant under adding `b`, so `A = Z/M`; hence each step adds an element until `Z/M` is reached, and `K` steps give `min(M, K + 1)`. This is the `|B| = 2` case of Chowla's theorem (1935), which holds for arbitrary modulus `M`. QED

Checks (`vw2_r2.py`): identity (ii) exactly on 2,000 (word, subset) pairs; 290 covering tests with `M | Delta`, `M <= K + 1`, 25 of them with composite `M` (25, 35, 49, 95, ...): 0 always reached.

*Scope (VW2).* `K` counts only sites with `gcd(X_j, M) = 1`, so it depends on `M`. `K` is linear in `p` only when the letter multiset is not concentrated (`K <= p -` the multiplicity of the most frequent letter); for example, words in `B0, B1` only have all commutators `-5`, useless for `5 | M`. The source report's observation that about `log2(l) + 4` sites suffice in practice is close to the trivial lower bound `2^K >= l` and proves nothing.

**Consequence.** No fixed prime and no divisor of `Delta` below about `K + 1` can certify non-integrality of a whole rearrangement class: some rearrangement with the same `(Q, D)` is divisible by it.

## 3. The Fourier floor (proved; VW2)

```text
R3.  For any multiset of N residues mod M with counting function f and A^(a) = sum e(a r/M) f(r),
        N/M + (1/M) sum_{a != 0} |A^(a)|  >=  1.
```

*Proof.* Parseval: `sum_a |A^(a)|^2 = M sum_r f(r)^2 >= M N` (since `f` is integer-valued, `f^2 >= f`), and `|A^(a)| <= N`, so `sum_{a != 0} |A^(a)| >= (MN - N^2)/N = M - N`. No hypothesis `N <= M` is needed. QED

So a bound of the form "main term plus the sum of `|A^(a)|`" for `#{w : Delta | C_w}` can never certify that the count is zero, however small the main term `N/Delta` is (section 4). Checks (`vw2_r3.py`): 3,000 random multisets (`M <= 400`): minimum 1.000000, attained by point masses. Real data at `(17,27)` (`N3 = 482`): true counts 5 (mod 71) and 0 (mod 14303); Fourier bounds 19.724 and 15.157.

*Scope (VW2).* The floor applies to bounds through `sum |A^(a)|` for unweighted counts. It does **not** exclude arguments that exploit signed cancellation among the terms `a != 0`, or non-negative smoothing weights.

## 4. The word-side budget (computed exactly; asymptotic exponent by a saddle point)

`N3(Q, D)` is the number of linear three-row words with totals `(Q, D)` (exact dynamic programme, `vw2_r4.py`; `N3(3,5) = 2`, `N3(17,27) = 482`, `N3(41,65) = 20,175,648`).

| `(Q, D)` | (3,5) | (17,27) | (29,46) | (41,65) | (94,149) | (147,233) | (200,317) | (253,401) | (306,485) |
|---|---|---|---|---|---|---|---|---|---|
| `log2(N3/Delta)` | -1.32 | -13.36 | -25.46 | -34.28 | -83.09 | -131.06 | -178.89 | -226.41 | -273.03 |
| Syracuse `log2(binom(D-1,Q-1)/Delta)` | 0.26 | 0.07 | -0.66 | -0.75 | -5.26 | -9.42 | -13.36 | -17.00 | -19.74 |

`log2 N3 / D` increases: 0.3301 (`D = 27`), 0.3733 (65), 0.3971 (149), 0.4166 (485). *Correction (VW2):* the source report's `0.417` is a finite-size value. The asymptotic exponent along `D/Q = log2 3`, from the saddle point of `1/(1 - L(x, y))` with `L = (2 x^3 y^5 + x^8 y^13)/(1 - xy)`, is **`0.42743` bits per unit of `D`** (at `x = 0.0840`, `y = 3.5484`). Margins per 2-adic digit: three rows `0.42743 - 1 = -0.5726`; Syracuse words `H(log3 2) - 1 = -0.0500`.

**Heuristic reading.** Under a uniform model the expected number of integral words is `N3/Delta`, astronomically small, and almost all of this improbability lies in the global condition `Delta | C_w` rather than in any local sieve. By section 3 it cannot be reached by Fourier bounds of the usual type either. (An integral cycle gives `p` integral rotations, so the expected number of integral cyclic classes is about `N3/(p Delta)`; this does not matter at these exponents.)

## 5. Calibration at the convergent (41, 65) (computed exactly; VW2)

`Delta = 420,491,770,248,316,829 = 19 * 29 * 17021 * 44835377399` (all four prime). Since `D - Q = 24 = 2a + 5b`, the compositions are `(a, b) in {(12,0), (7,2), (2,4)}`; a meet-in-the-middle count (`vw2_calib.py`, under 1 s) gives:

- 20,175,648 linear words (17,891,328 + 2,280,960 + 3,360); none integral.
- `#{19 | C_w} = 1,061,826` (fraction 0.052629, ratio to `1/19` 1.0000); `#{29 |} = 696,504` (ratio 1.0011); `#{17021 |} = 1,236` (ratio 1.0427, +1.5 sigma); `44835377399` never divides `C_w`.
- `max gcd(Delta, C_w) = 493,609 = 29 * 17021` (36 words), so the smallest denominator is `851,872,170,581 = 19 * 44835377399 = Delta^0.677`.
- `#{19 * 29 * 17021 | C_w} = 0` against a uniform expectation of 2.151.
- Exact gcd histogram: 1: 18,452,526; 19: 1,025,418; 29: 660,117; 551: 36,351; 17021: 1,143; 323,399: 57; 493,609: 36.

*Corrections (VW2).* The source report's "5-digit agreement with `1/l`" holds only for `l = 19` (3 digits for 29, about 4% for 17021, statistically consistent); the minimal denominator is `Delta^0.677`, not `Delta^0.69`. This is evidence for the uniform model, **not** a proof tool (section 3).

## 6. NOGO-DEN: natural gcd bounds are false for Syracuse words (proved by example; VW2)

For a 3x+k cycle with exponent word `e_0, ..., e_(Q-1)` put `C_w = sum_i 3^(Q-1-i) 2^(e_0 + ... + e_(i-1))`; the cycle start `x` satisfies `x Delta = k C_w`. Exact orbits (`vw2_r5.py`):

| system | start(s) | `(Q, D)` | `delta` | `Delta` | `gcd(Delta, C_w)` | `log gcd / log Delta` |
|---|---|---|---|---|---|---|
| 3x+29 | 3811, 7055 | (41, 65) | 0.01146 | `19 * 29 * 17021 * 44835377399` | `Delta/29` | 0.9170 |
| 3x+5 | 187, 347 | (17, 27) | 0.03856 | `5077565 = 5 * 71 * 14303` | `Delta/5` | 0.8958 |
| 3x+563 | 19 | (215, 426) | 59.079 | `log10 Delta = 128.24` | `Delta/563` | 0.9786 |

```text
NOGO-DEN.  "gcd(Delta_w, C_w) <= Delta_w^theta for all long words" is false for coefficient-1
{2,3}-sums (Syracuse words) for every theta < 0.917 at a convergent with small gap, and for every
theta < 0.978 at a word with Delta ~ 10^128.
```

So a closing argument must use the thinness of the three-row alphabet (or the exact `J`) in an essential way: an argument that applies verbatim to all Syracuse words would prove the no-positive-cycle statement for `3x+1`, and its natural quantitative versions are false there. At `(41, 65)` the three-row alphabet reaches only `gcd = Delta^0.323` (section 5), against `Delta^0.917` for Syracuse words at the same `(Q, D)`.

## 7. Integral cycles of scaled systems (computed; searched ranges only; VW2)

For `J' = kJ` (`k` odd, `3` not dividing `k`), integrality means `(Delta/gcd(Delta, k)) | C_w`. Two independent searches:

- **Word scan** (`vw2_r6.py`): all primitive cyclic words with `p <= 3` letters and `t <= 20`, `k <= 1500`.
- **Trajectory search** (`vw2_r6b.py`): odd starts `|n| < 30000` of `3x+k`, `k <= 1500`, parsed into three-row blocks (bridges `(2,2) -> row 0`, `(3) -> row 1`, `(2,5) -> row 2`).

Both find exactly the same 16 primitive cycles, all with `p <= 2` and none with `k = 1`: `k = 5` (fixed points of `(0,0)`, `(1,0)`), `k = 233` (fixed point of `(2,0)`, `Delta = 1631 = 7 * 233`), `k = 295` (word `[0 1]`, `Delta = 295`, cycle `381 -> 386 -> 381`), negative fixed points of `t >= 1` letters for `k = 17, 115, 473, 791`, four negative 2-cycles for `k = 139` (`Delta = -139`), and `k = 1219` (word `(0,3)(0,1)`, `Delta = -42665 = -35 * 1219`). The classical `3x+1` cycles `1, -1, -5, -17` (exponent words `(2)`, `(1)`, `(1,2)`, `(1,1,1,2,1,1,4)`) do not parse into the three rows. Completeness holds only within the searched ranges.

Consequence: an argument that is insensitive to `J -> kJ` for some `k <= 1219` cannot close the problem (it would exclude one of these cycles); together with NOGO-2 of [B_mixed_rows.md](B_mixed_rows.md), an argument must see `J` exactly.

## 8. Neighbouring convergents share no factor (proved; VW2)

```text
If |d q' - d' q| = 1, then gcd(2^d - 3^q, 2^d' - 3^q') = 1.
```

*Proof.* For a prime `l` dividing both, the lattice `{(a, b) : 2^a == 3^b (mod l)}` contains two vectors of determinant `±1`, hence `(1, 0)`, so `l | 2 - 1`. QED

This covers consecutive convergents and all Farey neighbours. Check: all 21 Stern-Brocot neighbour pairs on the path to `log2 3` with `q <= 3000` have `gcd = 1`. Non-neighbours can share factors (`2^3 - 3 = 5` and `2^10 - 3^6 = 295`). So convergent structure alone yields only binomial-type gcds (Lemma BIN of [E_J_arithmetic.md](E_J_arithmetic.md)).

## 9. Why the natural word-side routes stop, and the missing lemma (open)

Assessment (from the source report; not a theorem):

- **Small primes or small divisors of `Delta`:** defeated by Theorem LS (no Fourier needed).
- **Multiplicative orders, primitive divisors:** depend on `(Q, D)` alone, while one `(Q, D)` class has about `2^(0.427 D)` words; also the 3x+29 example has every prime of `Delta` except 29 dividing `C_w`, so the obstruction sat at one small prime that is not a property of `(Q, D)`.
- **Rotations and convergents:** all rotation conditions are one condition; convergent structure gives only binomial factors (section 8).
- **Norm form:** the norm is too large for generic words (section 1); the refined version, using integrality of the coefficients of the quotient, is circular.
- **The exact identity `sum_i ln(1 + J_i/(3^(Q_i) y_i)) = delta`:** the rational approximant has height `e^(Theta(pQ))`, far beyond what any lower bound for linear forms in logarithms can act on.
- **Word equidistribution:** defeated by the Fourier floor (section 3).

```text
MISSING LEMMA W (open; three-row S-unit non-divisibility at small gap).  There is an explicit Q0 such that
for every primitive three-row word w with Q_w >= Q0 and delta_w < delta0 (any fixed delta0, e.g. 1e-12),
        2^(D_w) - 3^(Q_w)  does not divide  C_w,
equivalently (gcd(Q, D) = 1)  theta^D - 3  does not divide  F_w(theta)  in Z[1/6][2^(1/Q)].

GCD-theta (open; a sufficient form).  gcd(Delta_w, C_w) <= 2^(theta D_w) for some theta < 1 and all
three-row words with delta_w < delta0 and Q_w >= Q0.
```

GCD-theta implies Lemma W: `Delta_w = 2^(D_w)(1 - e^-delta) > 2^(theta D_w)` for large `Q`, by Theorem G(a) (`Q < 10^150510.9`) or Rhin's bound beyond. Heuristically GCD-theta holds with room (`theta = 0.4274 + eps` is the counting value, section 4); it is **false** for the Syracuse alphabet (section 6), so it is a genuinely three-row statement. Any proof must use `J` exactly (NOGO-2; section 7), the sign of `Delta` (the classical `-17` cycle is a positive `{2,3}`-sum divisible by `|Delta| = 139`), and the thinness of the alphabet pointwise, with no Fourier step at the end. It is an S-unit gcd bound with an unbounded number of terms; known results of this kind (Corvaja-Zannier type) cover a bounded number of terms and are ineffective. It is of the same Erdős-ternary type as ML2 in [R2_band_row2.md](R2_band_row2.md).

## 10. Scripts

| script | content |
|---|---|
| `vw2_common.py` | letters, `C_w`, primality, extended gcd (module) |
| `vw2_r1.py` | R1 exact checks; norms by exact determinants; measured norm sizes |
| `vw2_r2.py` | commutators; Theorem LS identity and covering, including composite `M` |
| `vw2_r3.py` | Fourier floor sanity check and the `(17,27)` data (direct DFT, standard library) |
| `vw2_r4.py` | `N3(Q, D)` by dynamic programming, ratios, saddle-point exponent |
| `vw2_calib.py` | exact meet-in-the-middle calibration at `(41, 65)` |
| `vw2_r5.py` | NOGO-DEN orbits; neighbouring-convergent gcds |
| `vw2_r6.py`, `vw2_r6b.py` | scaled-system cycles by word scan and by trajectory search |

Commands are in [../README.md](../README.md), section 6.
