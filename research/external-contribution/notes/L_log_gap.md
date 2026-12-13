# Route L: a rigorous continued fraction of log2 3 and an explicit gap bound (Theorem G)

**Status.** The continued-fraction tables are rigorous computations. They were reproduced independently with a different algorithm (V6). Theorem G(a) is proved, re-checked by V6, with a corrected constant. Theorem G(b) is a literature input (Rhin), known to us only through a secondary quotation. The applications below were re-checked by V6 with exact integer comparisons and a rational lower bound for `ln(3/2)`, except where marked author-only.

## 1. Rigorous continued fractions

Both the author's script `l_cf.py` and the verifier's script `vv6_cf.py` follow the same method:

- They enclose `x = log2 3 = ln3/ln2` in a rational interval `[lo, hi]`.
- `ln2` and `ln3` come from integer series at scale `2^P`, with explicit floor-error bounds: each term has error `< 2`, and the tail is `< 2`.
- `l_cf.py` uses `ln2 = 2 atanh(1/3)` and `ln(3/2) = 2 atanh(1/5)`. `vv6_cf.py` uses Machin-type `acoth` formulas.
- The common CF prefix of `lo` and `hi` is the CF prefix of `x`, because cylinder sets are intervals.

At `P = 10^6`:

- 292,160 partial quotients are certified (V6: 292,161), reaching `q_n ~ 10^150510.9`.
- The same enclosure, mapped by a Moebius transformation, gives the CFs of `eta_01 = (5 - 3x)/(x - 1)` (rows 0, 1) and `eta_2 = (13 - 8x)/(x - 1)` (row 2), reaching `p < 10^150509.7`.

Cross-checks:

- The first 50 terms agree with OEIS A028507.
- An independent 40,000-digit computation agrees on 39,012 terms.
- The two certified tables agree term by term.

Large partial quotients, given as `(n, a_(n+1), log10 q_n)`:

- `(329, 2436, 167.4)`
- `(527, 3308, 272.4)`
- `(4311, 8228, 2234.2)`
- `(169724, 698813, 87490.5)`

Largest partial quotient `a*` of eta:

| row | below `10^499` | below `10^150509` |
|---|---|---|
| rows 0, 1 | `a* = 1653` | `a* = 349406` |
| row 2 | `a* = 2444` | `a* = 3494070` |

## 2. Theorem G

```text
THEOREM G.  Lambda := D ln2 - Q ln3, integers Q >= 1, D.
 (a) If q_n <= Q < q_{n+1} (convergents of log2 3, n <= 292158, i.e. Q < 10^150510.9):
        |Lambda| >= ln2 |q_n x - p_n| > ln2/(q_{n+1} + q_n) >= ln2/((a_{n+1} + 2) Q).
     Uniformly:  ln(1/|Lambda|) < ln Q + 13.824   (Q < 10^150510.9),
                 ln(1/|Lambda|) < ln Q + 8.4712   (Q < 10^499).
 (b) For all Q >= 1 (literature):  ln(1/|Lambda|) < 13.3 ln Q + 6.1256.
 Row form: for q_n(eta) <= p < q_{n+1}(eta), delta(p,T) = (eta p - T) ln(3/2) > ln(3/2)/((a_{n+1} + 2) p).
```

*Proof of (a).* This is the best approximation of the second kind together with `1/(q_n + q_(n+1)) < |q_n x - p_n|` (classical; Khinchin, Theorems 16-17), applied to the certified table.

The constants are as follows:

- The worst interval below `10^499` gives `ln((q_n + q_(n+1))/q_n) - ln ln2 = 8.4711858` at `n = 527`. The true gap there is `ln(1/|Lambda|) - ln Q = 8.4711344`.
- So `8.4712` is valid. The value `8.471` printed in the author's report is **false** by `1.3e-4` (V6).
- `ln(698813 + 2) - ln ln2 = 13.82365 < 13.824`.

**Source for (b).** Rhin's bound via Simons-de Weger, Acta Arith. 117 (2005), Lemma 12, which builds on G. Rhin (1987). We read it only as quoted verbatim in J. C. Lagarias, *Ternary expansions of powers of 2*, J. London Math. Soc. 79 (2009). We could not access the primary texts.

We need (b) only for `Q >= 10^150510.9`. In that range the repository's Laurent specialisation, `ln(1/delta) < 28 max{ln(4Q) + 0.38, 10}^2`, can be used instead in every application below.

**Comparison** (upper bounds for `ln(1/min_{Q' <= Q} |Lambda|)`):

| `Q` | CF (this note) | Rhin | Laurent (repository form) |
|---|---|---|---|
| `10^10` | 25.4 | 312 | 17,210 |
| `10^100` | 233 | 3,069 | 1.5e6 |

## 3. Generic replacement lemma

Any tail argument of the linear form `alpha p + beta > ln(1/delta)` with `alpha > 0` that the repository closes with Laurent for `p >= p_L` can be closed as follows:

- for `p < 10^150509`, by Theorem G(a), checked per CF interval at its worst point;
- beyond that, by Rhin or Laurent.

No argument for unbounded `p` can avoid a transcendence input altogether.

## 4. Consequences for repository statements

**Extension 5** (repository Theorem `thm:defect`: three one-exception classes). The repository's proof needs `(p-1) ln A - ln J > ln(1/delta)`. It uses Laurent for `p >= 2048` plus 6,136 exact endpoints. With the CF bound alone the inequality holds for every `p >= 3` in all rows, and for every `p < 10^150509` (Rhin or Laurent beyond). The finite part shrinks to the single case row 2, `(p,t) = (2,1)`: `Delta = 5077565`, `R = 13226976`, `R mod Delta = 3071846 != 0`. Rows 0 and 1 at `p = 2` have `Tmax = 0`. Re-checked by V6.

**Extension 6** (repository Theorem `thm:multidefect`: span `<= floor(3p/4)`). The repository's proof needs `p ln A - (3p/4 - 1) ln b - ln j > ln(1/delta)`. It uses Laurent for `p >= 8192` plus 24,568 exact endpoints covering 46,475,110 pairs. The CF bound gives the inequality for every `p >= 1` in all three rows. The minimum margin is 0.064 (row 0 at `p = 2`, where `Tmax = 0`), 2.01 (row 1) and 7.09 (row 2). **The 24,568-endpoint list is not needed.** Re-checked by V6.

The statements of both theorems are unchanged; only their proofs become shorter and Laurent-free below `10^150509`. [S_single_row.md](S_single_row.md) gives stronger statements in the same families.

**Main theorem** (`p <= 26/81`). The tail cutoff `q0` drops from `2^33.98` to `2^24.37` (`P = 26`) and from `2^72.61` to `2^62.06` (`P = 81`). This alone does **not** improve 26/81, because the failing records lie in the finite region. The improvement to 34/91 is Route A. The cutoff values were computed by the author only.

## 5. Consequences for baselines found only in the author's extensions 7-9 addendum (not in the repository)

**The "<= k adjacent swaps from a primitive mechanical word" theorem.** The addendum proves it for `k <= 9` and `p >= 2^21`, with the criterion `mu_N p - ln(jb) > ln(1/delta)`, `N = 2k+1`. The new thresholds, re-checked by V6, are:

| row | `k` | thresholds |
|---|---|---|
| 0 | `k = 1..9` | `p >= 10, 20, 34, 51, 80, 127, 201, 437, 1185` |
| 1 | `k = 1..9` | `p >= 8, 16, 25, 42, 63, 107, 169, 321, 1030` |
| 2 | `k = 1..19` | `p >= 6, 10, 15, 21, 27, 34, 48, 58, 71, 87, 105, 129, 160, 201, 260, 362, 548, 902, 2390` |

So `2^21` becomes `1185 / 1030 / 71`, and row 2 admits up to 19 swaps. Below these thresholds the method says nothing; no finite check was run.

**The repeated-factor theorem** (`ceil(p/4)`). It reuses the extension-6 inequality and is now CF-based. Its sharp form reads `r >= theta0 p + (ln p + ln(j/b) + ln(a* + 2) - ln ln(3/2))/ln b`. Author-only.

## 6. Limits

- The CF bound is proven only up to the computed reach (`10^150510.9`). Beyond it, only `13.3 ln Q` (Rhin) or Laurent's `O(ln^2 Q)` is available.
- Statements that need `delta >= p^-(4.4+)`, such as CNT-a in [B_mixed_rows.md](B_mixed_rows.md), therefore remain **open beyond `10^150509`**.
