# Crossing the turn with a responding gravitational field

**What was integrated?** The [characteristic equations](MASTER.md) and the [matter perturbations](MATERIAL.md) on an evolving background with positive exterior mass. Three types of initial data were evolved at degrees 2, 12 and 48. The numerical example uses the **exponential response at rate 100**. The [separate nonlinear sign test](THRESHOLD.md) is an initial-slice result on finite oscillator backgrounds.

## Preparation

Reintegrate the [central launch](../../checkpoint_2026_12_13/bath/bath.py) with DOP853, retaining the exterior clock. The minimum occurs at $t_b=3.19634332$ after cutoff, with $a_b=4.60215557$, $\dot H_b=0.00380862$ in model units. Compare the turn and clock to the earlier [background](../../checkpoint_2026_12_13/bath/BATH.json) and [dust trajectory](../../checkpoint_2026_12_14/tensor/paths.py). Use wall time relative to the turn from $-0.4$ to $+0.4$. At the early endpoint the advanced time already exceeds the donor's exterior endpoint by the [causal bound](../../checkpoint_2026_12_14/tensor/PATHS.md). The entire triangle lies in the vacuum annulus. No donor perturbation law is used on this patch.

Specify data at the starting corner and on the initial light ray using (4) of [the master calculation](MASTER.md). All three columns start with $Y=0$ and satisfy the density relation for $z$. Use amplitudes $\epsilon=10^{-7}$ separately in model units, setting remaining unconstrained states to zero in the shifted wall coordinates.

1. **Compensated velocity.** Set $\delta u=\epsilon$, $\delta R=-u\epsilon$, $\delta\log n=0$. Adjust the residual energy label by $c^4\delta R$ at fixed oscillator state. Initially both density and momentum variations of the combined matter vanish. Pressure changes.
2. **Material density.** Set $\delta\log n=\epsilon$, $\delta R=h_m\epsilon$ at fixed comoving labels and internal state.
3. **Incident scalar gravity.** Set $P_+(s,t_0)=\epsilon\exp[1-1/(1-y^2)]$ for $y=(s+0.16)/0.13$ with $|y|<1$, zero elsewhere. The other two cases have $P_+(s,t_0)=0$.

These preparations are independent. Equal numerical amplitudes in different variables do not specify equal energies. The calculation leaves generation of the input data by the launch open.

## Results

The table gives the linear change in the **proper derivative of one third of material expansion**, evaluated at that element's shifted volume extremum. Entries multiply the chosen harmonic. Use [the event shift](INTRINSIC.md) with $h_v=-\dot{\bar\Psi}-H\bar A-\kappa^2(\bar v-B_4)/3$. For example a positive entry increases the acceleration where the harmonic is positive.

| Degree | Compensated velocity | Material density | Incident scalar gravity |
|---:|---:|---:|---:|
| 2 | $2.9652\times10^{-8}$ | $3.9679\times10^{-9}$ | $-6.9209\times10^{-10}$ |
| 12 | $4.3494\times10^{-7}$ | $6.7906\times10^{-8}$ | $-3.6228\times10^{-7}$ |
| 48 | $-5.6427\times10^{-6}$ | $-9.6342\times10^{-7}$ | $3.4779\times10^{-5}$ |

The largest correction is under 1% of $\dot H_b$ for harmonics of peak magnitude one. The example with no initial net density perturbation still changes the acceleration. The incident wave changes the scalar clock reading even with initially unperturbed material. These are first-order responses. No extrapolation to a finite-amplitude failure threshold is justified.

## Checks

The [solver](characteristics.py) uses the composite trapezoid rule along $s$, then an explicit trapezoid predictor and corrector in $t$ on the shrinking null triangle. It interpolates the static inverse tortoise map using a separate radial evolution. On grids with 256, 512 and 1,024 intervals on each side, the maximum change in $h_v$ under the last refinement is below $6\times10^{-10}$ for all columns. The ratio of the two successive grid changes is between 3.99 and 4.06, consistent with second-order convergence.

The solver evolves $z$ using momentum and monitors the unused density condition. Its maximum absolute residual on the fine grid is below $2\times10^{-15}$. A centered difference checks the intrinsic trace equation throughout the open time grid. In that equation use the normal expansion perturbation $h_v+\kappa^2\bar v/3$ in the shifted coordinates. The maximum residual is below $2\times10^{-12}$. At the turn, differentiating the material expansion numerically agrees with the trace and Euler evaluation to within $4\times10^{-12}$. These are absolute diagnostics for the stated amplitudes. Grid differences do not rigorously enclose truncation error.

Run the solver with the pinned root dependencies to compare against [the saved table and traces](SCALAR.json). The optional flag `--record` rewrites that table. Only the standard comparison is used by the verification runner.
