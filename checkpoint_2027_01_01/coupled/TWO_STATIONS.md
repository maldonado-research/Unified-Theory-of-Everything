# What two vacuum detectors should see

The computed difference at two radii should follow a rule that uses only the geometry **between** the detectors. For the cubic launch, the normalized difference between stations divided by the optical delay should approach $-0.02031294$ for the contrast of the two clouds. The corresponding value for the reference pulse is $-0.03385489$. Both predictions follow from the same vacuum transfer law. The ratio of their magnitudes, $3/5$, reflects the different powers at which the signals start. This provides a check on the waveform calculation without using any predicted particle moments.

## From curvature to an integrated response

Follow the [axial vacuum equations](../front/VACUUM.md) with $\lambda=4$. Use $u=t-z+z_*$, and take the same small positive $u$ at the two stations. Let $\Psi(u,z)=\psi(t,z)$ with $\psi=Z/r$. Write $\mathcal E$ for the angular tidal coefficient and define
$$
 G(u,z)=\lambda N^2r\int_0^u\mathcal E(s,z)\,ds
       =\Psi_u-\Psi_z+a\Psi,\qquad a=N'/N-r'/r .
$$
Here the integral is in the optical clock, the derivative on $\Psi$ with respect to $z$ holds $u$ fixed, and a prime on a background function denotes $d/dz$. Indeed the time integral of $-\psi_{tz}$ in the curvature formula equals $-\partial_z\psi$ at fixed $t$, hence $\Psi_u-\Psi_z$. The integration constant vanishes ahead of the wave. Equivalently $G=(\lambda/2)(R+S)+(N'/N)Z/r$ in terms of the evolved variables. These expressions apply to one pulse or a difference of pulses. For this derivation keep the physical normalization of the launch fixed as the observation delay changes.

In Schwarzschild vacuum
$$
 F=1-2M/r,\qquad r'=N_\infty F,\qquad N^2=N_\infty^2F,\qquad
 V=N_\infty^2 F(6/r^2-6M/r^3).
$$
Let $\mathcal J$ denote integration from zero to $u$ at fixed optical radius. At $r_2>r_1$ define $[f]_1^2=f(r_2)-f(r_1)$. For a wave with $G=O(u^k)$ and $\Psi=O(u^{k+1})$ uniformly on a neighborhood of the vacuum segment,
$$
 \boxed{G_2=G_1+A\,\mathcal J G_1+B\,\mathcal J^2G_1+O(u^{k+3})},              \tag{1}
$$
$$
 A=N_\infty\left[\frac{2}{r}+\frac{3M}{2r^2}\right]_1^2,\qquad
 B=\frac{A^2}{2}+\left[\frac{V}{4}-\frac{a^2}{2}\right]_1^2 .
$$
We require regular evolution through the front, no separate incoming disturbance there and fixed finite station radii. Equation (1) does not require a Taylor expansion of the wave injected by the matter.

## Why it works

The master equation is $2\Psi_{uz}-\Psi_{zz}=-V\Psi$. Integrate on the inward null ray from the empty front,
$$
 \Psi_z(u,z)=-\tfrac12\int_0^u (V\Psi)(s,z+(u-s)/2)\,ds .
$$
It follows first that $\Psi_z=O(u^{k+2})$. Differentiating in $z$ and using the same bound gives $\Psi_{zz}=O(u^{k+2})$. With smooth $V$, replacing the shifted arguments of the integrands by $z$ now yields
$$
 \Psi_z=-\tfrac12 V\mathcal J\Psi+O(u^{k+3}),\qquad
 \Psi_{zz}=-\tfrac12 V'\mathcal J\Psi+O(u^{k+3}).
$$
Integrating the definition of $G$ twice in succession gives $\Psi=\mathcal J G-a\mathcal J^2G+O(u^{k+3})$. Therefore
$$
 \begin{aligned}
 G_z&=(a'-V/2)\Psi+a\Psi_z-\Psi_{zz}/2\\
    &=(a'-V/2)\mathcal J G+
      (V'/4-aa')\mathcal J^2G+O(u^{k+3}).
 \end{aligned}
$$
Integrate across the segment and substitute once for the first integral of $G$ on the right. The repeated integral of $a'-V/2$ gives $A^2/2$. Since $a=N_\infty(3M/r^2-1/r)$, the single integral of $a'-V/2$ gives $A$ in (1). Both the projected curvature and scattering matter for this coefficient.

For $G_1=g\,u^k+O(u^{k+1})$ with $g\ne0$, (1) implies
$$
 \lim_{u\downarrow0}\frac{G_2/G_1-1}{u}=\frac{A}{k+1}.
$$
The reference pulse starts at $k=2$ from $R=-3r_*u^2/2+O(u^3)$ for a unit cubic launch. The difference starts at $k=4$ if $\Delta I_*\ne0$, since its tidal shear starts at order three. On a zero of the leading contrast the ratio test with $k=4$ is inappropriate. The additive law (1) still applies. Equal detector calibration and comparison at the same optical delay are essential.

## Test on the coupled run

[check_stations.py](check_stations.py) uses the two detector rows per setting in [results.csv](results.csv), resolution 24, at all four delays for each of three launch positions. The surface solution determines $M,N_\infty$ independently of the two readings. The measured radii imply unit optical separation. They give $A\simeq-0.1015646803$, $B\simeq-0.0137138701$. The table shows $(G_2/G_1-1)/u$ for the difference of the clouds.

| Squared lapse at launch | $u=0.01000$ | $u=0.00125$ | Limit |
|---:|---:|---:|---:|
| 1.005 | −0.02041580 | −0.02031822 | −0.02031294 |
| 1.025 | −0.02044858 | −0.02032697 | −0.02031294 |
| 1.070 | −0.02045446 | −0.02032694 | −0.02031294 |

For both the reference and difference, the discrepancy from the respective limit decreases over all four delays in these six series. At the shortest delay it is below 0.5% of the limit magnitude.

A second test predicts the small **gap** $G_2-G_1$ at $D=0.01$ from only the four readings at station one. At a given radius both reported channels are proportional to $G(u)/u^4$, with the same proportionality at the two stations. This factor cancels in the ratio. For the additive test remove the normalization before integrating. With $v=u/D$, interpolate $G_1(Dv)/v^k$ by a cubic in $v$ using the four sampled delays. Up to a common multiplier the interpolation data are the archived readings times $v^{4-k}$. A term $c_j v^j$ in this polynomial contributes
$$
 c_j\left[\frac{AD}{k+j+1}+\frac{BD^2}{(k+j+1)(k+j+2)}\right]
$$
to the predicted gap in the same units. In the three cloud contrasts the relative gap errors using only the first term range from $2.15\times10^{-4}$ to $2.23\times10^{-4}$. Including the second term lowers all three below $1.1\times10^{-5}$. The reference channel errors including the second term are below $2.2\times10^{-7}$.

This interpolation is a numerical diagnostic with four samples. The second detector uses the same simulation as the first. Agreement tests the radial transfer of the computed wave and cannot independently establish that the source in the cloud has the correct amplitude.
