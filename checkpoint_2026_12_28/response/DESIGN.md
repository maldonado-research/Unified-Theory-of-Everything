# How much error can a tidal test tolerate?

**Question.** A cloud has material that either stays stiff or starts stiff and relaxes to a quarter of its starting slope. Can a few readings of the returning wave distinguish these two laws even if we do not know where the active material lies?

The answer depends strongly on the allowed shapes. Here the unknown density of active mass is a nonzero, nonnegative mixture of three or four prescribed profiles. A single degree, $\ell=20$, is used. The [first return calculation](NUMERICS.md) gives 81 signed samples of each pure profile under each law. The [unrestricted inverse problem](RETURN.md) has different assumptions.

![Error thresholds and the sample times that attain them for three or four profiles.](tide.png)

## Why change the sampling times?

Consider the fractions of each of three equal populations assigned to the active law, leaving the rest soft. At the [previous reading times](../../checkpoint_2026_12_27/quiet/ECHO.md) $Y=0.80,0.95,1$, the new stationary instrument has an exact ambiguity in the stored table.

| Law | Inner | Middle | Outer |
|---|---:|---:|---:|
| Instantaneous | 0.01777458 | 0.18652428 | 0.26807777 |
| Relaxing | 0.02 | 0.25 | 0.50 |

The first row is rounded here. [The exact check](check_design.py) obtains it by solving for the instantaneous fractions at those times. The other samples separate these two particular cases. The old design addressed fractions under a known law.

## Optimal thresholds on the 81-point grid

We allow an independent additive error on every reading up to $\eta$ times the **true peak of that particular paired signal** before error and baseline drift. The peak is over all 81 noiseless samples. The test itself does not need the peak. A known baseline has already been subtracted. In the other cases we allow an arbitrary additive constant or an arbitrary affine function of time in each record. This model assumes exact clock registration and an unchanged sign convention.

| Profiles | Unknown baseline | Sample indices out of 0–80 | Threshold in parts per million |
|---:|---|---|---:|
| 3 | none | 46, 59, 68, 75, 79, 80 | 0.964002 |
| 3 | offset | 0, 48, 60, 69, 75, 79, 80 | 0.780456 |
| 3 | offset and slope | 0, 32, 49, 60, 69, 75, 79, 80 | 0.672463 |
| 4 | none | 53, 63, 70, 76, 79, 80 | 0.044335 |
| 4 | offset and slope | 0, 41, 54, 63, 70, 76, 79, 80 | 0.042139 |

Divide indices by 80 to obtain $Y$. Thresholds are rounded. **Below** each exact threshold, the listed readings guarantee discrimination. **At or above** it, even all 81 readings can agree for two competing models. This is worst-case, deterministic error. The examples provide neither a forecast of instrument precision nor a statistical confidence level.

## Proof on the saved decimals

Each column in [tide.csv](tide.csv) increases from zero to a positive peak on the last row. Divide each by its own peak. Keep instantaneous columns positive and negate the relaxing columns to form $A$. Write $B$ for the nuisance columns, chosen from $1,Y$ or empty. Every allowed noiseless shape divided by its peak is a convex mixture of the corresponding unsigned columns. Conversely any such mixture is realized by dividing the coefficients by the original column peaks and scaling the total active mass down if necessary. The two hypotheses may have different unknown active fractions.

Find the minimum
$$
 g=\min_{p\ge0,\ \mathbf1^Tp=1,\ z\ \mathrm{free}}\|Ap+Bz\|_\infty .
$$
Here $p$ combines the two vectors of peak contributions after dividing by the sum of their peaks. A common observed record forces $g\le\eta$ by the triangle inequality. In reverse, for a minimizing vector with positive mass on both sides, the column groups give two allowed signals. Split the residual between them in proportion to their peaks, with opposite signs. Both can then give the same record at $\eta=g$. A common rescaling keeps all underlying fractions in the physical range.

To attain the lower-error guarantee, take weights $w$ with $\|w\|_1=1$, $B^Tw=0$ and $A^Tw\ge g\mathbf1$. The sign of the weighted reading is positive for instantaneous material and negative for relaxing material when $\eta<g$. An error changes this weighted sum by at most $\eta$ times the signal peak. The baseline drops out exactly.

A floating-point linear program suggested the rows. To verify each answer without solver tolerances, form $H$ from the six active columns of $A$ and any nuisance columns. The active columns are the three profiles under both laws for the original test. For four profiles they are inner, outer and extra under instantaneous response, and middle, outer and extra under relaxation. Let $J$ select the rows in the table. With $e$ equal to six ones followed by zeros, set
$$
 v=H_J^{-T}e,\qquad g=1/\|v\|_1,\qquad
 w_J=gv,\qquad (p_{\rm active},z)^T=g H_J^{-1}\operatorname{sign}(v).
$$
Other weights and mixture entries vanish. The [rational certificate](check_design.py) verifies all the inequalities above, all rows and inactive columns included. It also checks that every selected weight is nonzero, every active coefficient is positive, and only the selected rows saturate the bound. These rows are necessary to attain the full threshold on this grid. Indeed any equally good separating weights must saturate the same inequalities against this minimizing vector, hence use only these rows and obey $H_J^T w_J=ge$. Invertibility fixes all weights. If a subset attained the same minimum, convex separation of its feasible residuals from the open norm ball of radius $g$ would provide such weights supported on that subset.

## A deliberate failure

Apply the original six weights to the new **instantaneous** profile with beta parameters $(8,12)$. Its signed score is about **−2.10 ppm** of its peak. The old rule gives the wrong answer even without noise. Optimization with the enlarged family restores the guarantee at a cost of roughly a factor of 22 in required precision. The [grid test](check_tides.py) evaluates the stored weights on refined calculations. Exact optimality is certified only for the original saved grid. Timing errors, uncertain baseline curvature and additional radial shapes all merit separate tests.
