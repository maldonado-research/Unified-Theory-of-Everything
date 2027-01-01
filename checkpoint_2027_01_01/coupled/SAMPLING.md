# How much numerical noise does subtraction introduce?

For the [two previous clouds](../front/NUMERICS.md) at squared lapse 1.005, estimating the **local** geometric contrast by independent random samples would take about $4.54\times10^{23}$ draws per cloud for 1% relative root mean square error. Integrating a signed weight on common samples reduces that estimate to $1.34\times10^6$ draws. These are variance calculations for specified estimators. Neither number estimates the cost of a waveform calculation.

## Three unbiased estimators

Let $f_0,f_1$ be the energy-only distribution and the quadratic distribution with amplitude $1/8$. Set $v=p_r/W$, $W^2=1+p_r^2+p_\perp^2$, and use
$$
 dP_i=f_i W\,d^3p/\rho,\qquad
 X=\frac{(p_\perp/W)^4}{(1-v)^2},\qquad h=\frac{f_1-f_0}{f_0}.
$$
The local density $\rho$ is known and common. The signed difference is supported away from the outer energy cutoff where $f_0$ vanishes. Thus $h$ is bounded and $dP_1=(1+h)dP_0$. In the [geometric signal](../front/GEOMETRIC.md) $I_i=\rho\,\mathbb E_i X$, so $\Delta I=\rho\,\mathbb E_0(hX)$. Put $\bar X=(X(v)+X(-v))/2$ at fixed transverse and absolute radial momentum. Since $h$ and the baseline are even, $\mathbb E_0(h\bar X)=\mathbb E_0(hX)$.

For $n$ independent samples per distribution used, write relative mean squared error as $K/n$. Direct variance addition or conditional expectation gives

$$
\begin{aligned}
 K_{\rm separate}&=\rho^2(\operatorname{Var}_1 X+\operatorname{Var}_0 X)/(\Delta I)^2,\\
 K_{\rm common}&=\rho^2\operatorname{Var}_0(hX)/(\Delta I)^2,\\
 K_{\rm paired}&=\rho^2\operatorname{Var}_0(h\bar X)/(\Delta I)^2\le K_{\rm common}.
\end{aligned}
$$

The separate estimator uses $n$ independent draws from each cloud. The common and paired estimators draw only from the baseline. The paired estimator averages both signs per draw. The variance ordering of the last two follows from conditioning on $|p_r|$ and $p_\perp$. There is no general guarantee of a large gain from common sampling for arbitrary distributions.

## Numbers for the matched pair

| Squared lapse | Separate $K$ | Common $K$ | Paired $K$ |
|---:|---:|---:|---:|
| 1.005 | $4.53533\times10^{19}$ | 133.887 | 128.757 |
| 1.025 | $8.55786\times10^{19}$ | 147.264 | 144.048 |
| 1.180 | $5.57133\times10^{32}$ | 1838.59 | 1835.07 |

Multiply by $10^4$ and round up for 1% relative RMS, using the unrounded values. Close to a zero of the contrast, relative error is a poor criterion. Assess absolute error there.

[The calculation](check_context.py) integrates the exact estimator weights by deterministic quadrature without drawing random samples. It uses the [previous distribution approximation](../../checkpoint_2026_12_30/phase/check_replay.py), 48 decimal digits and two quadrature orders (32 and 48) in squared energy and direction cosine. The relative change of all nine variance factors was below $10^{-14}$ at fixed distribution approximation. The check also compares both first moments against [the archived table](../front/geometry.csv).

The large improvement comes from carrying the distribution difference directly. Merely reusing random seeds would not implement this estimator. The calculation assumes access to both population models. It changes neither the detector sensitivity nor the physical signal. Spatial discretization, transport error, imperfect calibration and finite arrival-time resolution remain separate issues.
