# Checking the delayed response with stored energy

A smaller transfer coefficient can help the field reach the crest when the response is slow. This [independent Radau calculation](positive.py) uses the [positive tracker energy](THERMO.md) with $\kappa=5\times10^{-14}$, zero bath exchange and the [guarded launch data](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json). Time starts at cutoff. The saved data supply the initial geometry and material state. We repeat the evolution from cutoff only.

## Thirteen comparisons

With the main profile area fixed at 0.161, both the physical and normalized filters gave the following outcomes for the center and orthogonal pulses. Four cases contribute to each row.

| Response time $\tau$ | First scalar event | Time of first radius minimum |
|---:|---|---:|
| $10^{-6}$ | Crest | 3.17625 to 3.18465 |
| $10^{-5}$ | Crest | 3.16804 to 3.17711 |
| $10^{-4}$ | Stall below the crest | Integration stopped at stall |

In the thirteenth test, keep the center pulse, normalized filter and $\tau=10^{-4}$ but reduce the area to 0.120. The field now crosses the crest at 0.0198661. The shell reaches a minimum radius of 4.6023774 at 3.1871492. This is a single additional test of the area change.

**How large is the heat cost?** In all four stalls the potential shortfall $V_b-V(\phi)$ exceeds 0.0014. Each shortfall is more than 1,000 times the energy density contributed to the radiation bath by controller heating, including compression up to the stall. Transferring that heat alone to the scalar at the stall would leave an energy deficit. This comparison does not bound earlier changes in force or in the amount left in the store.

## A separate evolution of the geometry

Put $c=a/4.7$, $M=c^{-2}$ and $K=c^2 H$. With $Z=3(e+p)$ the junction constraint eliminates $\mu$ from the evolution of $K$,

$$
\dot K = c^2[2e(2+e)-(1+e)Z]-1/4.7^2,
\qquad \frac{d\log c}{dt}=K/c^2.
$$

Here $Z=3u^2+4R-2\kappa\Delta b$ for the physical filter and $Z=3u^2+4R+4Q$ for the normalized filter. The mass parameter $\mu$ enters the residual check. Alongside $\phi,c^3u,X=c^2x,d=c^4D,r=c^4\rho$ and $Y=B/M^\sigma$ we integrate the energy equation $\dot e=-HZ$ as a separate check against the component sum. The [results](POSITIVE.json) record the maximum absolute errors on accepted steps. They also record the controller's contribution to $r$ up to the crest or stall,

$$
T=\int_0^{t_{\rm event}} c^4\kappa(B-b)^2/\tau\,dt.
$$

The heating contribution to physical energy density at that event is $T/c^4$. Before activation $X=X_0 e^{-\lambda t}$ and $d+X^2/2$ is constant. We split the integration at the resulting threshold time, resolve the departure from zero, and then stop at either the crest or a downward zero of scalar velocity. Only the crest cases continue through the shoulder to a zero of $H$ with positive derivative. A stall concerns the first climb only.

## Numerical checks

Run `python positive.py` to compare the saved events with two Radau resolutions. The finer integration reduces relative tolerance from $10^{-8}$ to $3\times10^{-10}$, reduces the component tolerances proportionally, and halves every maximum step. Both resolutions check the junction constraint and total work to within $10^{-9}$, positive bath densities, $J>0.85$ and positive acoustic margins on the accepted states. The largest fine-run junction and work residuals were below $3.5\times10^{-12}$ and $1.6\times10^{-12}$ respectively. These checks do not cover arbitrary disturbances or supply a microscopic theory.
