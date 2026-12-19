# What if the initial state is unknown?

**GitHub supplement to [Edition 46](https://doi.org/10.5281/zenodo.25401842) · 19 December 2026**

Three readings suffice in the [calibrated experiment](DESIGN.md). Remove the assumption that all the material starts in a single known state, and those readings can miss the difference between **0% and 100% stiffer material in the middle population**. In the enlarged table model at least six samples are needed. We find six that suffice. Yet the six-reading calculation fails a test using data from a finer grid. This is a result about sensitivity and the need for independent calibration.

## A paired experiment

Use the same three equal-mass populations as before, ordered outer, middle and inner. Within each allow both initial states from [the calculation](SIGNAL.md). In population $j$ let $a_j$ be the fraction that is prepared and stiff, and $b_j$ the fraction that has fixed initial labels and is stiff. Here stiff means $\sigma=1$. Assume $a,b\ge0$ and $a+b\le1$ componentwise. The rest is soft, with $\sigma=0$. Compare to a control where all matter is soft **with the same initial states**. We observe the paired difference alone. No measurement of the separate control, initial strain or occupancy fractions is supplied.

This assumes independent subpopulations in the dilute comparison at fixed angular degree. All see the same zeroth-order wave. At this order their changes in the gravitational field add. This model allows preparation to vary by population. A single unknown common preparation parameter would pose a different problem.

Write $P,F$ for the 321 by 3 prepared and fixed expansion columns in [the data](response.csv). Let $p$ be the largest absolute entry of $P$, and use this same unit even for mixtures containing fixed material. Put
$$
 x=\binom{a}{b},\quad M=[P\ F]/(3p),\quad
 T=[I_3\ I_3],\quad y=Mx+e,\quad \|e\|_\infty\le\eta.
$$
The target is $Tx=a+b$. The six columns span a huge range. The error bound refers to the **paired difference divided by $p$**, independent of the particular composition. It is an absolute error in these normalized units.

## An exact ambiguity with three readings

Use indices $I=(253,304,320)$, counting from zero. Set
$$
 u=(2/5,-1,2/5)^t,\quad b_*=-F_I^{-1}P_Iu,\qquad
 d=\binom{u}{b_*}/(1-b_{*,\rm middle}) .
$$
Numerically $b_*\simeq(1.1571,-4.1382,12.4458)^t\times10^{-11}$. Split $d$ into its componentwise positive and negative parts, $d=d^+-d^-$. Each part is a feasible composition. The middle total is zero in $d^+$ and one in $d^-$. The paired signals agree exactly at all three chosen times because $M_I d=0$. The rest of the history distinguishes them.

These two cases can even share the same control. The sum of the absolute prepared and fixed entries for each profile is at most one. Allocate the absolute prepared entry to the prepared state and the remainder to the fixed state. In each case assign any unused share of either state to the soft material. The same construction applies to the lower bound below.

## Why at least six samples are required

Let $S$ be any selection of at most five distinct nonzero times and put $r=|S|$. The [rational check](check_preparation.py) proves that every three rows of $(F-P)$ at positive sampled times are independent. Divide each row by its first coordinate and treat its last two coordinates as a point in a plane. For each point, the directions to later points, reduced to coprime integer pairs up to sign, are distinct. This excludes every collinear triple without a numerical tolerance. The zero-time row carries no information.

On $\ker T$ the measurement acts as $(P_S-F_S)/(3p)$ on a vector of three free parameters. Its rank there is $\min(r,3)$. If $M_S$ determined $T$ then $\ker M_S\subseteq\ker T$, requiring
$$
 6-r\ \le\ \dim\ker M_S\ =\ \dim(\ker M_S\cap\ker T)
 =3-\min(r,3).
$$
This is impossible for $r\le5$. The inequality constraints do not rescue exact recovery. A sufficiently small perturbation of the interior point $x_i=1/4$ along a missing direction stays feasible and changes the totals. Even a deterministic adaptive rule follows the same path on two such inputs when the rows are chosen along the interior point's noiseless history. This proof concerns the finite table, including its small early entries.

## Six times attain the full worst-case bound

Choose $J=(174,228,267,296,314,320)$ on the same time grid. The matrix $M_J$ is invertible. Let $W=M_J^{-1}$, $g=\|TW\|_\infty$ (maximum absolute row sum) and
$$
 v=W(-1,1,-1,1,-1,1)^t .
$$
Exact evaluation of the stored decimals gives
$$
 \|Mv\|_\infty=1,\qquad
 \|T|v|\|_\infty=(Tv)_{\rm inner}=g\simeq746270.29 .
$$
Here $|v|$ is componentwise. Only the six chosen rows attain the unit bound. Thus the optimal worst-case maximum fraction error using all 321 samples is
$$
 \boxed{\min(1/2,g\eta)} .
$$
For the upper bound, use $TW y_J$ clipped to the unit interval or report one half for each total, whichever gives the smaller guarantee. For the lower bound, set $c=\min(\eta,1/(2g))$. Use $2cv^+$ and $2cv^-$ as the two compositions. Both are feasible by the absolute-value identity. Opposite errors $\mp cMv$ give identical complete data, while the inner totals differ by $2cg$. No estimator using more of this table can improve the guarantee. This does not assert uniqueness of the optimal sampling schedule.

Compared with the prepared-only gain 2447.32 in the same units, the cost of allowing both starting states is about **305 times greater**. A one-percentage-point worst-case guarantee would require an error in unscaled expansion coefficients of at most $p/(100g)\simeq7.44\times10^{-29}$. No physical apparatus is assumed to reach this number.

## A failed numerical transfer

Repeat the calculation with 1600 core intervals and 640 receiver intervals, retain every other receiver sample and round as in the original export. On this table the same six indices pass the rational certificate with gain about 746238. The similar gains do **not** make the two inverses interchangeable.

Set the true totals to $(1,0,0)$, with the stiff outer population starting at fixed labels. Use the refined column $F'_{\rm outer}/3$ as data and the original inverse to estimate the totals. Before clipping,
$$
 TW F'_{J,\rm outer}/(3p)\simeq(-4.45,1.16,4.81)^t\times10^7 .
$$
Clipping gives $(0,1,1)$, wrong in every component. The out-of-range values flag a failed calibration. A fit must reject such a case. It would be misleading to interpret the clipped numbers as a measurement. The test uses exact rational matrix operations on both sets of exported decimals, so rounding in the matrix inversion cannot explain this discrepancy. Neither grid is a certified continuum solution.

The six readings solve the noiseless problem on a specified table. They do not provide a reliable measurement across grids. Test separate preparation measurements, additional angular probes and uncertainty in the forward equations before inferring a physical composition.

Run `python -B check_preparation.py` here with the [pinned environment](../../docs/VERIFICATION.md). The script regenerates the finer table in memory. [Checked output](PREPARATION.txt) · [Original three-reading result](DESIGN.md)
