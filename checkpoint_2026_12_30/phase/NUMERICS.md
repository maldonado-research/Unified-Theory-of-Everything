# Which stations make a difference?

The test compares two specified distributions, $\alpha=1/8$ and $0$, on the [compact sphere](SPHERE.md). Its static observables agree everywhere. We calculate the difference in the fourth velocity moments accessible through the [initial tidal response](AXIAL.md). The numbers refer to an idealized experiment in matter.

![Radial, mixed and tangential changes in the fourth moments, with an enlarged view of the second tangential sign change](velocities.png)

The figure connects grid samples and magnifies a part of the core. The two views have different vertical scales. The signs concern differences between positive distributions. The individual fourth moments are nonnegative.

## Coordinates and data

Run `python -B sphere.py > /tmp/velocities.csv` in this folder with the [pinned dependencies](../../requirements.txt). The [stored table](velocities.csv) has one row for each squared lapse $x=1+i/200$ from the center through $x=1.2$. Use the clock normalized at the center, $8\pi G=c=1$ and central density one.

| Columns | Interpretation |
|---|---|
| x, y | Squared lapse and squared areal radius |
| F, rho, P | $1-2m/r$, density and one pressure, identical for both clouds |
| A, B, C | Changes **per unit** $\alpha$ in the energy-weighted radial, mixed and total transverse fourth moments |
| tail | $\int_x^{6/5} h(t)t^{-3/2}dt$, also per unit $\alpha$ |

Divide the last four columns by eight for this pair. The central radial change is $1.265\times10^{-11}$, with a tangential change $8/3$ as large. These central values are limits. The axial stations below exclude the center.

[The code](sphere.py) integrates (3) of the sphere calculation in $x$, with $D=m/r^3$ and $Y=r^2$. It starts with $D(1)=1/6$ and $D_x(1)=\rho_x(1)/10$ from the integral for $D$. A 64-node Gauss rule gives the three integrals in [the tail formula](NOISE.md). The entire matter radius is about $5.6182355113$, the mass $0.3506567456$ and the surface value of $F$ is $0.8751719308$. The contrast ends much earlier, at squared radius about $1.05920152$.

[Refinement](check_profile.py) halves the step cap, tightens the integration tolerance and uses 96 quadrature nodes. A separate integration in areal radius evolves the mass itself up to the edge. A [direct calculation from particle momenta](REPLAY.md) checks all three fourth moments, the unchanged stress and the two tangential reversals. Neither grid spacing nor reported digits are measurement errors.

## Discrimination with an unknown drift

Use only the off-diagonal angular reading of [the mixed preparation](AXIAL.md), on the plateau at $\theta=\pi/4$. Choose the plateau to cover all 39 interior rows $1.005\le x\le1.195$. After division by the known $\varepsilon\lambda$ and multiplication by $-32/(3\sqrt F)$, subtract the predicted baseline. In these units the two signal vectors are $0$ and $v_i=C_i/8$. Assume an unknown affine calibration error $a+b y_i$ and arbitrary additional errors of absolute size at most $\eta$ per station. The affine parameters are fitted separately under either hypothesis. The drift assumption applies **after** calibration, and the geometry is known.

The smallest noise bound that permits ambiguity is
$$
 \eta_*=\tfrac12\min_{a,b}\max_i |v_i-a-b y_i|.
$$
Indeed the two possible data sets overlap precisely when their noiseless predictions can be brought within $2\eta$ in maximum norm. The midpoint then works under either hypothesis. For $i<j<k$ let $d_{ijk}$ be $v_j$ minus the chord joining $v_i,v_k$ evaluated at $y_j$. The chord residual cancels every affine drift. Its absolute coefficient sum is two. Thus $\eta_*\ge |d_{ijk}|/4$. For the maximizing triple in this table, shift the chord by $d_{ijk}/2$. Its error on **every** row is at most $|d_{ijk}|/2$, proving equality. Two distinct stations alone allow an affine fit with zero error.

| Nuisance allowed | Threshold $\eta_*$ in central density units |
|---|---:|
| None, half the largest absolute value | $5.74578\times10^{-12}$ |
| Constant, one quarter of the range | $4.85173\times10^{-12}$ |
| Affine in $y$, best triple | $4.64739\times10^{-12}$ |

The three squared lapses **1.005, 1.020 and 1.195** attain the full grid threshold for affine drift. [Exact rational arithmetic on the decimal table](check_design.py) checks all 9,139 triples and the attaining line. This is exact for the stored numbers, subject to rounding in the underlying model. Separation is guaranteed **strictly below** the threshold. At equality ambiguity is already possible. Unknown spatially varying gain, uncertain station positions, time differentiation and model mismatch require their own error budgets. No instrumental sensitivity or external detection follows.
