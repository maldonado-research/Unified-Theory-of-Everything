# Three readings and an exact noise limit

Can the expansion contrast tell us which kind of material was in the cloud? In a specified three-parameter experiment the answer depends strongly on **when** the receiver is read. This section uses a discrete measurement model. The [continuum result](INVERSE.md) has separate assumptions.

## A test with known layer shapes

Use the [three profiles](SIGNAL.md), in the order outer, middle and inner. They overlap. Give each one third of the spherical mass. Within each profile a fraction $\alpha_j\in[0,1]$ has slope $\sigma=1$ and the rest has $\sigma=0$. Treat the two materials as independent populations with a common spherical pressure ratio. At first order in mass their signed differences add. Compare with the same cloud made entirely of the $\sigma=0$ material. This comparison holds the geometry fixed and assumes a known incident wave and initial state. It requires a calibrated baseline.

Let $C$ be the three signed receiver expansion columns of [the table](response.csv) for one initial state, with each column normalized as in [the forward calculation](SIGNAL.md). Put $p=\max_{ij}|C_{ij}|$, $A=C/(3p)$. Our normalized measurement model is
$$
 y=A\alpha+e,\qquad \|e\|_\infty\le\eta .
$$
Thus the error unit in the table's expansion coefficient is $p$, before division by three. The 321 receiver samples are separated by 0.0000025. We count from zero.

## A certificate on all 321 samples

Take the three indicated rows of $A$ to form $B$ and set $W=B^{-1}$. Multiply the three readings by $W$ and clip each result to $[0,1]$. The error in coordinate $j$ is bounded by $g_j\eta$, where $g_j$ is the absolute row sum of $W$. For noise so large that this exceeds $1/2$, simply use $1/2$ in that coordinate.

| Initial state | Sample indices | Outer gain | Middle gain | Inner gain |
|---|---|---:|---:|---:|
| Fixed labels | 229, 297, 320 | 197.53 | 373.29 | 558.13 |
| Prepared | 253, 304, 320 | 397.73 | 1270.98 | 2447.32 |

The [exact check](check_design.py) treats the saved decimals as rationals. It verifies that $v=W(1,-1,1)^t$ satisfies
$$
 \|Av\|_\infty=1,\qquad |v_j|=g_j .
$$
Only the selected three rows reach this maximum. These indices were found by optimizing the response of the tabulated model. The certificate makes them reproducible without the optimizer.

**No estimator using all 321 readings can improve the worst-case maximum error under this model.** Put $g=\max_j g_j$ and $b=\min(\eta,1/(2g))$. Two allowed compositions are
$$
 \alpha_\pm=(1/2,1/2,1/2)^t\pm b v .
$$
Admissible errors $\mp bAv$ make their entire observed histories identical. At least one estimate has maximum coordinate error at least $bg$. The three-reading rule above attains the resulting bound
$$
 \boxed{\inf_{\widehat\alpha}\ \sup_{\alpha,e}
       \|\widehat\alpha(y)-\alpha\|_\infty=\min(1/2,g\eta).}
$$
This proof allows nonlinear estimators and even adaptive choice of samples on this grid. It is a statement about simultaneous, arbitrarily signed bounded errors. Statistical averaging for random errors is a different problem.

The comparison times 0.0004, 0.0006 and 0.0008 give gains 4960 and 185135 in the two cases, respectively. The selected times reduce these gains about 8.9-fold and 75.6-fold. To keep the worst fraction error within one percentage point requires $\eta\le0.01/g$, about $1.79\times10^{-5}$ and $4.09\times10^{-6}$. In the units of the forward calculation these correspond to errors around $8.61\times10^{-16}$ and $2.27\times10^{-26}$. These small numbers are requirements within a simulation. No instrumental precision is assumed.

## A test on different grids

We chose fractions $(0.2,0.8,0.4)$ and solved one mixed source with profile $\sum_j\alpha_j b_j/3$. Only the species that changed slope contributes to the difference, so this source integrates to less than unit mass. The other matter is present in the common background. [The test](check_mixture.py) computes the signal on two other grids and uses only the three chosen readings for the inverse. Neither forward grid generated the reference matrix. We interpolate the coarse history to the published times.

| Initial state | Core and receiver intervals | Recovered fractions |
|---|---:|---|
| Fixed labels | 600 and 160 | 0.200060, 0.799968, 0.400002 |
| Fixed labels | 1600 and 640 | 0.199942, 0.800031, 0.399998 |
| Prepared | 600 and 160 | 0.200123, 0.799879, 0.400023 |
| Prepared | 1600 and 640 | 0.199881, 0.800118, 0.399976 |

Both tests share the forward equations, geometry and numerical scheme. The maximum fraction discrepancy is below 0.00013. This one synthetic example does not establish the precision of the matrix for all inputs. The minimax identity is exact only for the archived matrix. In particular the observed discretization changes can exceed the noise allowance for a one-percentage-point guarantee. Unknown input data, additional gravitational effects, finite mass and model error would require a larger uncertainty set.
