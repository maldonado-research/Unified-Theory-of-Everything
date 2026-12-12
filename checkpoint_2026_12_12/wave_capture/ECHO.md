# A finite reservoir separates the two outcomes

An echo provides a test of the boundary assumptions without extrapolating a numerical integration for $10^{64}$ model time units. In the [wall model](WALL.md), the reservoir wave moves one unit of internal distance per unit of conformal time $\eta=\int d\tau/a$, counted from first light. Make the end at distance $\ell$ perfectly reflecting. The first reflected disturbance returns to the coupling point at $\eta=2\ell$, provided the shell accumulates that much conformal time. For an initially empty reservoir the endpoint history and integrated stress agree with the half-line solution until this first return. The internal wave first meets the mirror at $\eta=\ell$. A finite line with a reflecting end conserves its energy apart from work and the coupling at zero.

For the base interaction, the [continued expansion estimate](BASIN.md) bounds the remaining conformal interval by $2\sqrt{y_0}/k$ at any qualifying snapshot, where $y=a^{-2}$. In both numerical reference runs at elapsed time 12,000 this bound is below $5\times10^{-30}$. The value of $\eta$ at the snapshot has finite numerical precision. The tiny remainder is a bound in the equations, not the precision of the computed total.

## A conformal clock for the adjusted model

Use the notation and low-energy conditions of the [finite-time proof](RECOLLAPSE.md), and assume $r_0>0$. Work up to the first subsequent $H=0$ on the no-echo trajectory. Define

$$
\epsilon_0=\frac{L_0+d_0^2}{r_0},\qquad
J=4V-u^2-3P,\qquad \alpha=\arctan(aH).
$$

Since $\dot L\le-0.002L+79H^2 b_{\max}^2d^2$, the bound $0\le H\le0.0002$ gives

$$
a^{-4}\frac{d}{d\tau}\big[a^4(L+d^2)\big]
\le(4H-0.002)L+(79H^2 b_{\max}^2-2H)d^2\le0 .
$$

Meanwhile $a^4r$ is nondecreasing. Thus $(L+d^2)/r\le\epsilon_0$. The same absolute-value bounds on the terms of $J$ give $|J|\le4.3(L+d^2)$, since $|4V-u^2|\le4E$. The Friedmann and acceleration equations imply the identity

$$
\frac{d\alpha}{d\eta}
=\frac{\dot H+H^2}{y+H^2}
=-1+\frac{-2e^2+(1+e)J}{e(2+e)+\mu y^2}.
$$

In particular, if $\epsilon_0\le10^{-10}$, then

$$
\left|\frac{d\alpha}{d\eta}+1\right|
\le s_0+\tfrac{4.3}2(1+s_0)\epsilon_0<3\times10^{-8}=\delta
$$

using $e\le s_0\le1.9\times10^{-8}$. Hence $H$ crosses zero with negative derivative and

$$
\eta_0+\frac{\alpha_0}{1+\delta}
\le\eta_{\rm end}
\le\eta_0+\frac{\alpha_0}{1-\delta}.
$$

The angle uses the positive $H$ and curvature of the snapshot. This estimate needs no subtraction of nearly equal terms in the Friedmann equation. The underlying snapshot still comes from numerical integration.

## Prediction for an ideal mirror

| Incident mixture | First turn $\eta$ | Base limiting $\eta$, approximate | Adjusted $\eta$ at end of expansion, approximate |
| --- | ---: | ---: | ---: |
| Center | 0.79027 | 4.57290 | 6.14384 |
| Offset | 0.78016 | 4.53962 | 6.11057 |

The [computed states](RESULTS.json) give $\epsilon_0<4\times10^{-19}$ in both adjusted runs. The analytic margins apply to exact states satisfying the inequalities. The quoted endpoints use rounded numerical inputs, without an interval enclosure of the trajectory.

**Set $\ell=2.5$ in the same internal units.** The return at $\eta=5$ lies above both base totals and below both adjusted endpoints. The base solutions never see that echo. In the adjusted model, the first echo arrives during expansion. Its front is the start of the support, even if the amplitude is zero at the front itself. The initial drive starts continuously and excites the reservoir. For a mirror the outgoing amplitude returns with a sign set by the boundary condition. Each local amplitude is a conformal derivative divided by $aQ=a^{5/2}$, so $h(\eta)=\pm[a(\eta-2\ell)/a(\eta)]^{5/2}r_Y(\eta-2\ell)$ for $\eta\ge2\ell$. Neumann reflection gives the plus sign and Dirichlet the minus sign.

This test uses the full evolution only until the predicted first echo. After that, $h$ can be nonzero and the source receives $r_A=-h$. Continued use of a one-way gap stress would be inconsistent. **The contraction theorem applies to the no-return model.** It does not decide the final outcome after an echo. A length above 3.1 avoids a return through the computed expansion phase for both choices, subject to the same numerical qualifications. No physical length or observable cosmological signal is inferred.
