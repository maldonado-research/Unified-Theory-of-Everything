# Can a stronger wave make up for a late one?

**No single change of amplitude can restore exact cancellation after a coherent positive delay of a nonzero signal in this model.** More generally, no mixture of delayed copies can replace the on-time signal, even with signed weights, except by putting unit weight exactly on time and zero net weight at every detectable range of delays. The statement concerns a complete, noiseless expansion history with the material data fixed. It gives no lower bound uniform as the delay tends to zero.

This test changes the initial phases of the [prepared source](ACTION.md). It is independent of the finite frequency projection illustrated in [the local experiment](NUMERICS.md). Translating every oscillator by the same **coordinate** time delay $\Delta$ rotates its phase by $-n\pi\Delta/L$. The proper delay is $N\Delta$. A common translation preserves conservation, spherical support and oscillator energy. Independent timing errors at different radii generally do not preserve the prescribed stress solution.

## Translate the gravitational field before transmission

Use the static core null variables $U=T-x,V=T+x$, $x=\arctan r$. Let $F(U)=\Phi(U,V_0)$ be the incoming master trace required by the [inverse through the dust](../../checkpoint_2026_12_15/incident/TRANSMISSION.md) for zero angular expansion contrast on the receiver. Write $U_0\le U\le U_1$ and $V_0=V_i(0)$ in that notation. Assume fixed quiet initial fronts, the same spherical trajectories, constitutive laws and initial marker data, no earlier cell echo, and the [first-contact domain](../../checkpoint_2026_12_15/incident/PREPARATION.md). In particular no return from the receiver has reached the donor. Take the smooth rounded target with $F\ne0$. The [receiver inverse](../../checkpoint_2026_12_15/causal/INVERSE.md) and dust inverse together imply that two such traces producing the same entire expansion history must agree.

For $0\le\Delta\le d$, require $V_0-d>-U_0$ and a quiet exterior before first contact. The switched perturbation has finished on the part of the translated ray with $U-\Delta\ge U_0$, since there $V_0-\Delta>-U_0$. Require the source to stay separated from the dust during its active interval, with no additional signal. The free solution needed on this rectangle is unique,
$$
 \Phi(U,V)=F(U)+\int_{U_0}^U du\int_V^{V_0} P(u,v)\Phi(u,v)\,dv,\quad
 P(u,v)=\frac14\left(\frac{\ell(\ell+2)+3/4}{\sin^2 x}-\frac{1/4}{\cos^2 x}\right),
 \quad x=(v-u)/2.
$$
Extend by zero before the front. The shifted incoming data for the actual moving donor are
$$
 F_\Delta(U)=\Phi(U-\Delta,V_0-\Delta).
$$
Both arguments shift. The background motion of the donor and receiver does **not** shift. Thus the result is common to all compatible preparations with this quiet front, regardless of the freedom in the unseen interior data. A general new source which also changes the waveform need not obey this test.

## Why averaging delays does not solve the problem

Let $U_*$ be the left endpoint of the support of $F$ on the segment. The integral equation is triangular, so $F_\Delta$ vanishes before $U_*+\Delta$. No scalar multiple of a late copy can equal $F$. For the following stronger version allow any finite signed measure $\mu$ on $[0,d]$ of gains times delays, meaning that the input is $\int F_\Delta\,d\mu(\Delta)$. Assume the rectangle can be continued as a mathematical vacuum solution down to $V_0-(U_1-U_0)-d$ without a coordinate singularity. This holds in the central example. This continuation is an auxiliary calculation independent of the earlier physical source.

Evaluate this continuation on the static cylinder $V=V_0-U_1+U$ and call the result $H(U)$. As a map of $F$ this is identity plus a bounded Volterra integral on the compact segment. Indeed iterating the rectangle equation bounds the correction by a constant times $\int_{U_0}^U |F(s)|ds$. Hence $H$ and $F$ have the same onset by Grönwall in both directions. The continuation of the shifted trace on the cylinder is exactly $H(U-\Delta)$ since $P$ is invariant under simultaneous shifts, and the shifted solution satisfies the same zero front condition. The continuation therefore converts the mixture into ordinary convolution.

If the expansion is exactly cancelled, uniqueness gives $\int F_\Delta d\mu=F$. Thus $(\mu-\delta_0)*H=0$ through $U_1$, also extending $H$ by zero before the front and truncating after the segment. By the Titchmarsh convolution support theorem for compact distributions (Hörmander, *The Analysis of Linear Partial Differential Operators I*, Theorem 4.3.3), the left endpoints of support add for nonzero factors. Consequently
$$
 \boxed{\mu|_{[0,U_1-U_*)}=\delta_0|_{[0,U_1-U_*)}.}
$$
For the signed-measure version one can first convolve the measure with the one-sided step truncated beyond the entire observation, then apply the ordinary integrable-function version. Its primitive has the same onset by distributional differentiation. Delays at or beyond the horizon cannot be resolved if the initial value is zero. The condition is also sufficient for a continuous quiet front. In particular a continuous delay distribution, used as a mean waveform with fixed gain, cannot produce exact hiding. The inverse can be poorly conditioned in noise.

## First-order timing sensitivity

Differentiating on the ray gives
$$
 \left.\partial_\Delta F_\Delta(U)\right|_{0^+}
 =-F'(U)+\int_{U_0}^{U}P(u,V_0)F(u)\,du.
$$
For a smooth compatible front this cannot be proportional to $F$. Proportionality would give a homogeneous first-order Volterra equation with zero initial value, hence $F=0$. For a differentiable response in the uniform norm, injectivity of the linear input-to-rate map therefore leaves a strictly positive first-order distance to the one-dimensional space of amplitude changes. Smooth input with compatible derivatives and the earlier finite-window linear evolution suffice. The finite-dimensional space is closed. This argument gives the sign of the distance without an ill-conditioned numerical inverse.

Let $Q$ be the quiet expansion contrast divided by its absolute peak and $W$ the response to the delayed wave alone in the same units. For any finite time grid the exact minimum over a real wave amplitude multiplier $\alpha$ is
$$
 \min_\alpha\|Q+\alpha W\|_\infty
 =\max_{i,j:\,|W_i|+|W_j|>0}
 \frac{|Q_iW_j-Q_jW_i|}{|W_i|+|W_j|}.
$$
Use $\|Q\|_\infty$ if $W$ vanishes. Necessity follows by eliminating $\alpha$. For sufficiency each nonzero $W_i$ gives an interval centered at $-Q_i/W_i$ of radius error divided by $|W_i|$. The pair bounds make all intervals intersect. Zero entries are covered by pairing with any nonzero entry. A pair attaining the maximum witnesses why one gain cannot fit the two times better.

## Degree 20 numerical test

In [the script](check_delay_response.py) take $b=0.000024$ and $d=b$. Reconstruct the initial wave and evolve it forward to $V_0$ as in the [earlier test](../../checkpoint_2026_12_15/incident/NUMERICS.md). Translate on a strip with eight transverse intervals and the full vacuum potential. At 200 receiver intervals we also interpolate directly from the two-dimensional forward wave. The relative discrepancy in translated trace is below $10^{-11}$, while omitting the $V$ shift at delay $b$ changes the trace by more than $10^{-8}$. Evolve the dust, the annulus and the free receiver using the original clocks and the original marker. At 800 receiver intervals the quiet peak is $3.61046\times10^{-5}$. The zero-delay residual at unit amplitude is $1.69\times10^{-6}$ of this peak.

| Delay / $b$ | Peak fraction, fixed amplitude | Best multiplier | Smallest peak fraction | Witness indices out of 800 |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | 0.005465 | 1.00632 | 0.0008183 | 601, 800 |
| 0.10 | 0.05399 | 1.06577 | 0.008225 | 603, 800 |
| 1.00 | 0.47131 | 2.05136 | 0.084526 | 621, 800 |

Doubling amplitude would already require four times the energy in the signal oscillators. This optimization allows unrestricted amplitude and assumes enough spherical budget or spare energy. A budget restriction could only worsen the optimum. The witness times are grid samples, not certified continuum extrema.

| Intervals | Unit amplitude sensitivity | Sensitivity with best amplitude correction | Best peak at delay $b$ |
| ---: | ---: | ---: | ---: |
| 200 | 0.5473362 | 0.0818813 | 0.0845050 |
| 400 | 0.5473365 | 0.0818780 | 0.0845209 |
| 800 | 0.5473366 | 0.0818773 | 0.0845258 |

Sensitivities are per unit $\Delta/b$. We propagated the analytic ray derivative, subtracting the response of the fixed marker. The second sensitivity minimizes its sum with a multiple of $-Q$, the ideal on-time wave contribution. At 800 intervals the maximum deviation of the actual change from its linearization is $8.75\times10^{-6}$ at delay $0.01b$ and $8.74\times10^{-4}$ at $0.1b$. These grid checks support the estimated sizes in this example. The exact timing obstruction above follows from the equations and the inverse hypotheses.

## Reproduce the interactive curves

Run `python -B export_response.py > timing.csv` alongside [the exporter](export_response.py). Each row gives time as a fraction of the receiver interval, the quiet contrast divided by its peak magnitude, and the wave contributions alone at delays of 1%, 10% and 100% of the switch duration. For any multiplier add that multiple of one wave column to the quiet column. The website uses this linear superposition and the optimum multipliers from the calculation. The display joins successive time samples and makes no interpolation between delays.
