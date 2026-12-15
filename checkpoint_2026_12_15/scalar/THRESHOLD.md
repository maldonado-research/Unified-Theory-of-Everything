# The first point to reverse and its threshold

**Within the analytic family of [initial data at the turn](BULK.md), the whole shell can have a strict volume minimum while one material element has a strict volume maximum.** This section locates the change of sign for every angular degree $\ell\ge2$. The result also holds when the integrated marker count is fixed.

Let $L=\ell(\ell+2)$, $B=12a_b^2\dot H_b$ and $h_b=e_b+p_b$. Use the finite oscillator backgrounds of [the first turn](../../checkpoint_2026_12_13/bath/TURN.md), including [the mixtures](../../checkpoint_2026_12_14/net/SPECTRA.md). The spatial profile of the material energy density $R$ is
$$
R/R_b=\exp f,\qquad f=\varepsilon Q_\ell-C(\varepsilon),\qquad
0\le\varepsilon\le1,\qquad
Q_\ell(\chi)=-\frac{\sin[(\ell+1)\chi]}{(\ell+1)\sin\chi}.
$$
Here $\chi$ is angular distance from a pole. Either take $C=0$ or preserve total marker count with $C=(4/3)\log\langle e^{3\varepsilon Q_\ell/4}\rangle$. In the latter case $C'$ is a weighted mean of $Q_\ell$, initially zero and nondecreasing since its derivative is $3/4$ times a variance. Thus $0\le C'\le1$ and $0\le C\le\varepsilon$ in both cases. The scalar field, its proper velocity and all comoving energy labels start homogeneous. The spatial metric is initially round. The bulk tidal density adjusts to satisfy the constraint.

## Sign and precision

There is a unique critical value $\varepsilon_*$ for the **first loss of strictly positive local volume acceleration**. It obeys
$$
\boxed{\frac B L <\varepsilon_*<\frac B{L-0.00083}},
\qquad
0<\frac{\varepsilon_*}{B/L}-1<0.000104 .
$$
Below it, every element has a strict local minimum at the chosen slice. Above it, the negative pole has a strict local maximum. At equality the second derivative vanishes there. Higher derivatives would be needed to classify that event. Both integrated volumes in [the volume calculation](BULK.md) still have a strict local minimum. The precision statement brackets a threshold for given background data. It does not determine the background factor $B$ from observations.

To prove this put $\delta=R_b(e^f-1)$, $M(f)=-3h_b\delta-2\delta^2$ and $\Theta=\theta/3$. Equation (2) of the [local construction](BULK.md) gives
$$
\mathcal D\Theta=\dot H_b+M(f)+\frac{L\varepsilon Q_\ell}{12a_b^2}
                 +\frac{\varepsilon^2|D Q_\ell|^2}{48a_b^2}.
$$
Since $3h_b=3u_b^2+4R_b$,
$$
M'(f)=-(3u_b^2+4R_b e^f)R_b e^f.
$$
For $f\le1$, $|M'|\le(3h_b+8R_b)3R_b<L/(12a_b^2)$ using $R_b<0.00051$, $h_b<0.00102$ and $a_b<4.7$. At fixed positive $\varepsilon$, the first three terms therefore increase with $Q_\ell$. The last term is nonnegative and vanishes at $Q_\ell=-1$. This identifies a global minimum at the chosen pole. For even degree the opposite pole ties it.

The minimum times $12a_b^2$ is
$$
B-L\varepsilon+12a_b^2 M(-\varepsilon-C).
$$
The last term begins at zero, and its derivative in $\varepsilon$ is positive and below $12(4.7)^2(6h_b R_b)<0.00083$. Thus the minimum decreases strictly through zero in the displayed bracket. It crosses inside the allowed parameter interval since $0.55<B<1.81$ and $L\ge8$. The rational inequalities are checked [here](check_threshold.py).

## A concrete scale

At $\ell=20$, $L=440$. Even without a precisely known $B$, an amplitude of $1/880$ guarantees a strict minimum everywhere. An amplitude of $1/220$ guarantees a strict maximum at the pole. With $C=0$ the latter corresponds to a deficit of about 0.454% in the material energy density at the pole. The scalar energy and tension are excluded from this percentage.

At high degree the critical log amplitude decreases as $1/L$. Small amplitude and small first spatial derivatives alone cannot protect this sign, since the acceleration contains a Laplacian. This is an exact initial sign comparison under the stated laws. The initial expansion is zero in all these examples. They give no growing-mode rate, no generation mechanism for the profile, and no guarantee of a physical continuum description on arbitrarily small scales.

The [figure](figure.py) uses this latter example with $C=0$. Bound $|M|<10^{-8}$ since $|\delta|\le0.00051/(220-1)$. For the lower edge take $\dot H_b=0.00226$, subtract the error bound and use the smaller of $2Q_\ell/(12a_b^2)$ at the two radius endpoints. For the upper edge use $0.0068$, add the error and the larger endpoint term, then add $(20/220)^2/[48(4.542)^2]$ for the squared gradient. These are enclosing curves, not trajectories of two individual shells.
