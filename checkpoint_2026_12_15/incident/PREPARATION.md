# From a null trace to an initial wave inside the dust

We construct a particular early solution of the linear Einstein and matter equations with one prescribed expansion history. It differs from the original quiet preparation by prearranged radiation in the core. All traces below refer to one real scalar harmonic of degree at least two, with its normalization held fixed. Use a smooth transfer law and enough derivatives for classical [bulk reconstruction](../scalar/MASTER.md), with flat matching to the quiet front. The clamped law has a [different regularity problem](REGULARITY.md).

## Specify the experiment

* Keep the spherical background and compensated marker data of the [receiver calculation](../causal/INVERSE.md). Demand zero first-order expansion contrast at equal material proper time from activation through a short interval past saturation. Compare within the same background, fixing the angular harmonic. This is a condition on a function of time, not merely on the endpoints.
* Use the [smoothed trigger](../causal/GATE.md) with a fixed sufficiently small width. Restrict the time interval to the smooth early material phase before the next join. Use an interface already in the [pressureless phase](../return_wave/DONOR.md), no other waves ahead of the first ray, and identical perturbations on the two copies. The [timing calculation](DELAY.md) gives margins for the central example. For small changes of the trigger, strict inequalities on a compact interval persist by continuous dependence.
* Let $T_i=0$ on the interior static slice at last emission. Fix $\chi=\arctan r$, $U=T_i-\chi$, $V=T_i+\chi$. A signal travels outward on constant $U$. The radial coordinate $\chi$ is distinct from the material scalar variation used in the receiver equations.

Invert the matter and the receiver first, giving $f_w$. Then [invert the vacuum gap and the dust](TRANSMISSION.md). This gives $F(U)=\Phi_i(U,V_0)$ with $U_0\le U\le U_1<0$, $V_0=V_i(0)>-U_0$ in the notation with donor **proper** time zero at the first contact. The characteristic endpoints $U_0,U_1$ label the first and last required arrivals. They lie strictly after the dust emission ray. Both matter and metric data before the first contact are unperturbed in the donor's neighborhood.

## One preparation with a quiet extension

Choose zero field on $U=U_0$ down to $V=-U_1$. This extends the front into the past of the initial slice as a mathematical convenience. Solve
$$
 \Phi(U,V)=F(U)+\int_{U_0}^U du\int_V^{V_0} P(u,v)\Phi(u,v)\,dv,\qquad
 P=\frac14\left(\frac{k^2+3/4}{\sin^2\chi}-\frac1{4\cos^2\chi}\right),
 \quad\chi=(v-u)/2 .
$$
The kernel is bounded on this rectangle in the core. Repeated substitution converges, since the $j$th iterate of the integral operator has norm at most $(\|P\|_\infty \Delta U\Delta V)^j/(j!)^2$. The sign follows by differentiating to $\Phi_{UV}=-P\Phi$. Set $x_1=-U_1$, $x_0=-U_0$. Read off the position and velocity on $T_i=0$:
$$
 p(x)=\Phi(-x,x),\qquad
 v(x)=(\Phi_U+\Phi_V)(-x,x),\qquad x_1\le x\le x_0 .
$$
Here $\Phi_U=F'(U)+\int_V^{V_0}P\Phi\,dv$ and $\Phi_V=-\int_{U_0}^U P\Phi\,du$ with the other coordinate fixed. Outside $x_0$ set both data to zero. All derivatives agree there since the contrast data are flat at the first front. Inside $x_1$ use any smooth continuation, for instance extend the original target slightly later and multiply the extended data by a smooth cutoff before the center. One can taper within an arbitrarily narrow open collar by allowing large derivatives. The [cost of the unseen continuation](MINIMUM.md) matters.

By finite propagation the inner continuation cannot affect the required signal. The data vanish near the donor on the initial slice. The master reconstruction uses only derivatives and smooth coefficients on the support, so the metric satisfies the linear constraints and introduces no additional matching at the center or dust. The quiet spherical solution remains unchanged along the dust up to first contact. Once the wave reaches it, the inverse solves the same five ordinary differential equations and both characteristic matching conditions as the forward problem. Uniqueness at fixed degree follows from the vacuum integral equations and [coupled estimate](../return_wave/ESTIMATE.md). This gives the required response up to the specified endpoint. The construction is local to the causal domain and fixes neither a past source nor a global solution.

## What is determined

Data on $[x_1,x_0]$ are sufficient when the exterior part of the slice is quiet. They are **not unique**. On $V_c=x_0$ the field $H(U)=\Phi(U,V_c)$ is fixed by the receiver and zero front for $V_c\le V\le V_0$. The field on the second edge $U=U_1$, $x_1\le V\le V_c$, is free up to corner compatibility. This freedom redistributes initial motion between the two propagation directions. The [minimum](MINIMUM.md) uses the regular static solution on the free side. The numerical test compares this choice with the extra quiet extension above.

## Forward calculation without prescribing a hidden rate

On the triangle from the initial slice to $V_c$ and up to $V_0$, extend $p,v$ by zero for $x>x_0$. At any $U,V$ with $V\ge-U$, set $u_L=\max(U_0,-V)$. D'Alembert's formula with a potential gives
$$
 \Phi(U,V)=\frac{p(-U)+p(V)}{2}
 +\frac12\int_{-U}^V v(x)\,dx
 -\int_{u_L}^U du\int_{-u}^V P(u,w)\Phi(u,w)\,dw .
$$
For $V>x_0$ this uses a quiet characteristic rather than a physical extension beyond the core. The remaining triangle at the donor uses $F(U)$, the interior trace from the dust, and the [forward triangular integral](../causal/INVERSE.md). Its incoming derivative drives the junction. In the gap the field at fixed exterior $U$ equals its dust value minus
$$
 \int_{V_o(U)}^V dz\int_{U_w(0)}^U P_o(u,z)\Phi_o(u,z)\,du,
$$
where $P_o$ is the exterior potential divided by four. The integral in $u$ with a minus sign gives the incident exterior derivative at the dust. These operations let the two incident derivatives and the interface respond self-consistently. Finally evolve the receiver with its actual arriving wave, freeing the rate. [Numerics](NUMERICS.md) supplies the discretization, convergence and an incorrect-velocity control.
