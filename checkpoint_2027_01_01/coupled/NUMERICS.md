# Does the coupled wave reproduce the static prediction?

We used [the same two equilibria](../../checkpoint_2026_12_30/phase/SPHERE.md) and [the same geometric launch](../front/GEOMETRIC.md) in all comparisons. The [solver](SOLVER.md) computes the wave without using the leading coefficient or the feedback formula. The [comparison](limits.py) computes those predictions separately by pressure quadrature. Both use the same equilibrium model. We chose three nonzero positions from the previous [geometric data](../front/geometry.csv) and two numerical zeros from that model. These are targeted checks.

## Two receivers and four delays

Each row below compares the static leading moment $\Delta I$ with the extrapolated normalized integral of tidal shear $F$ from [equation (6)](FEEDBACK.md). The receivers have areal radii 5.95032683 and 7.30140499 in model units. The last two columns compare the slope of the feedback correction at zero delay. All evolved entries here use resolution 24 and the nearer receiver.

| Launch $x=N_*^2$ | Static $\Delta I$ | Evolved intercept | Static slope | Evolved slope |
|---:|---:|---:|---:|---:|
| 1.005 | 1.255562e−11 | 1.255566e−11 | −1.442258e−13 | −1.442252e−13 |
| 1.00983390708 | ≈0 | −3.7822e−17 | 4.005661e−14 | 4.005705e−14 |
| 1.025 | −7.893199e−12 | −7.893218e−12 | 9.514203e−14 | 9.514184e−14 |
| 1.05130061079 | ≈0 | 8.5235e−18 | −5.466458e−15 | −5.466475e−15 |
| 1.070 | 1.330676e−12 | 1.330678e−12 | −1.241829e−14 | −1.241822e−14 |

For $h=0.00125$, extrapolate $a$ using $[a(4h)-6a(2h)+8a(h)]/3$. This is exact for a quadratic. Apply it separately to $F$ and $(F-F^{[1]})/d$. Delay $8h$ supplies a trend check. This extrapolation assumes smooth behavior beyond the leading expansion and can amplify discretization errors. We have no rigorous bound on the extrapolated error.

Across the three nonzero launches and both stations the maximum relative discrepancy in the intercept falls from $2.31\times10^{-4}$ to $1.35\times10^{-5}$ to $3.11\times10^{-6}$ as resolution increases from 8 to 16 to 24. At the zeros use absolute discrepancies, at most $3.79\times10^{-17}$ at 24. The largest relative slope discrepancy across all five launches at 24 is $1.11\times10^{-5}$ or less. [Vacuum transfer](TWO_STATIONS.md) also predicts the small difference between the station readings.

**The total can mask feedback.** At the inner zero, delay $h$, resolution 24, near receiver, $F=1.31618\times10^{-13}$ while feedback contributes only $4.80035\times10^{-17}$. The first pass itself has subleading terms. At $x=1.025$ the corresponding $F$ is $-7.86211\times10^{-12}$ against a reference value of $5.94195\times10^7$. That ratio is about $-1.32\times10^{-19}$. Taking the difference of two ordinary floating-point waveforms would lose this signal. The calculation carries the signed source difference directly. These ratios concern time integrals in the model. They do not translate into instrument sensitivity without a physical model of source, calibration and noise.

## Six responses

The [order data](orders.csv) store `Rk` for the reference outgoing field $R_k/d^{k+2}$ and `Fk` for $F^{[k]}/d^{k-1}$ at each pass $k=1,\ldots,6$. Multiply `Fk` by $x(k+3)!(k-1)!/[24(-J_o)^{k-1}]$ and extrapolate. Compare with the straight line $g_*+2(k-1)H_o/J_o$ from [the recurrence](FEEDBACK.md). Each series uses its own largest absolute predicted value as the error scale. This avoids singular percentages when the line starts at zero.

| Launch | Peak line discrepancy at 12 | At 20 | Peak absolute second difference at 20, same scale |
|---|---:|---:|---:|
| Inner zero | 8.30e−5 | 5.34e−6 | 4.49e−6 |
| Middle | 6.38e−4 | 4.79e−5 | 1.32e−5 |
| Outer zero | 6.56e−4 | 6.63e−5 | 1.29e−5 |

The [check](check_orders.py) also compares reference terms with their factorial formula and the reconstructed sum with the coupled solution. The [figure](feedback.png) uses the predictions and near receiver values at 20. The feedback *slopes* and the slopes of the plotted lines can have opposite signs because the rescaling includes powers of $-J_o$.

## Sensitivity to discretization

The [main table](results.csv) contains 60 runs at three resolutions with 12 energy nodes, 12 direction nodes, 6 lag nodes per segment, 4 orbit steps, optical spacing 1/4096 and a six-point stencil. Another 24 runs at resolution 16 change one setting at a time at two launches and the two endpoint delays. In both tables each run records near then far.

| Single change | Peak relative change in $F$ | Peak relative change in feedback |
|---|---:|---:|
| Energy nodes to 18 | 2.41e−5 | 6.31e−7 |
| Direction nodes to 20 | 1.30e−4 | 8.02e−6 |
| Lag nodes to 9 | 3.34e−4 | 2.39e−5 |
| Orbit steps to 8 | 4.21e−6 | 1.54e−6 |
| Optical spacing to 1/8192 | 1.22e−8 | 1.34e−9 |
| Stencil reduced to four points | 9.85e−3 | 6.29e−4 |

The peak absolute normalized vacuum constraint residual for the contrast falls from 0.0385 to 0.000803 to 0.000129 or less on the main grids. The corresponding reference values are below 0.000030, 0.0000059 and 0.0000020. These are checks on the output of the coupled solve. The artificial controls suppress some sources and need not obey the physical constraint.

## Joint refinement

The [refined table](refined.csv) repeats every launch and delay at resolution 32 with 16 energy nodes, 16 direction nodes, 8 lag nodes, 8 orbit steps, spacing 1/8192 and the six-point stencil. Relative to resolution 24 the maximum change in $F$ was $9.81\times10^{-17}$ in absolute units. At the three ordinary positions the maximum relative change was $7.98\times10^{-6}$. Feedback divided by delay changed by at most $6.60\times10^{-19}$ in absolute units.

| Launch | Refined intercept at near station | Refined feedback slope at near station |
|---|---:|---:|
| 1.005 | 1.2555644e−11 | −1.4422576e−13 |
| Inner zero | −3.9682e−17 | 4.0057032e−14 |
| 1.025 | −7.8932106e−12 | 9.5142055e−14 |
| Outer zero | 7.5010e−18 | −5.4664856e−15 |
| 1.070 | 1.3306752e−12 | −1.2418276e−14 |

The largest relative intercept discrepancy away from zeros is now 2.111 parts per million across both stations. The largest relative slope discrepancy over all five positions is below $1.06\times10^{-5}$. Refinement is not monotone. For example, at the inner zero the estimated intercept moves slightly farther from zero and the normalized vacuum constraint defect at the shortest delay rises from about $4.8\times10^{-5}$ to $1.30\times10^{-4}$. Away from the zeros the refined peak defect is below $2.18\times10^{-6}$. Time and depth resolution change together here. The calculations cannot exclude a common modeling error or a systematic extrapolation bias.

## Run the calculations

Use the [pinned Linux environment](../../docs/VERIFICATION.md) with a C++17 compiler and assertions enabled. From this directory run the following commands. They leave the archived tables intact. The worker counts are optional and default to one.

```sh
export OPENBLAS_NUM_THREADS=1
python -B summary.py
python -B check_refined.py
python -B check_live.py
python -B campaign.py 3 > /tmp/coupled-main.csv
python -B campaign.py 3 --refined > /tmp/coupled-fine.csv
python -B orders.py 3 > /tmp/coupled-orders.csv
```

The three jobs regenerate 84, 20 and 24 runs in table order, each with two station rows. The order study uses resolutions 12 and 20 at three positions. For an independent regeneration, compare the numerical columns by launch, delay, grid and receiver. Expect small platform differences. The [selected rerun](check_live.py) illustrates the comparison. Regression tolerances were set after examining these calculations. They are implementation checks.

The first nine columns specify launch squared lapse, delay, resolution, energy, direction and lag node counts, stencil size, orbit steps and optical table spacing. `nt` gives the number of time samples. `radius` and `time` locate the readout. `full`, `first`, `feedback`, `common` and `frozen` use the [normalization in the solver](SOLVER.md). The two constraint columns record signed relative defects. `iterations` and `residual` record the largest count and final relative update among the three principal iterations. The order table appends six pairs of scaled coefficients.

The [background check](check_background.py) uses independent radial quadrature. [Manufactured data](check_operator.py) test all three metric integrals. [Particle kernel checks](check_stream.py) compare compiled responses with independent integrations. [Algebraic checks](check_feedback.py), [sign tests](check_extrema.py), [arrival comparisons](check_results.py) and [joint refinement checks](check_refined.py) address separate parts of the argument.
