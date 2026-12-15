# Replaying the inferred incoming wave

Can the [inverse calculation](INVERSE.md) be run backwards and then forwards on the actual transfer background? Here we do that for two different questions. Both use linear variations per unit initial fractional marker contrast in a single harmonic. The rate is one third of the logarithmic material volume rate at equal proper time. Times are in the model units of the [central launch](../pulse/TRANSFER.md).

## Keep the incoming profile twice continuously differentiable

The [jump test](JOINS.md) predicts that a wave hiding the rate until saturation must let the signal reappear if it remains $C^2$. To pick a definite continuation for the test, let $f_*$ be the piecewise exact cancellation profile. Subtract **only** $J(t-t_b)_+^2/2$ from it, where $J=[f_*'']$ and $t_b$ is saturation. Stop at the next join $\phi=0.04W$. This gives a $C^2$ profile through saturation. No source for that profile in the earlier universe is assumed.

![The expansion contrast rises from zero after the trigger saturates. The calculated response at degree 20 follows the leading cubic curve.](signal.png)

On the rate-100 exponential background, the following readings use $\tau=t-t_b$ and $\theta=A_3\tau^3+o(\tau^3)$. The end time is $\tau\simeq0.0002222153$. The last column uses the finest grid.

| Degree | $A_3$ | Rate contrast at end | Ratio to $A_3\tau^3$ |
|---:|---:|---:|---:|
| 2 | 6,128.78 | $6.72546\,10^{-8}$ | 1.0000603 |
| 20 | 275,616 | $3.02438\,10^{-6}$ | 1.0000223 |
| 48 | 1,498,288 | $1.64409\,10^{-5}$ | 1.0000215 |

The [calculation](reappearance.py) evolves the **difference** between these two incident profiles. All differences vanish at saturation. Superposition avoids subtracting two nearly equal rates. The jump amplitude comes from the material state at saturation. We also [estimate it independently](check_jump_trace.py) by fitting the two sides of the rescaled master trace. The [replay](check_reappearance.py) tests convergence and positivity. Different smooth continuations have the same leading coefficient and can give different later rates. No common macroscopic detection threshold follows.

## Test the ideal piecewise inverse through transfer exit

Use the [finite reservoir](../memory/SOLVER.md) with 16,384 modes and $T=6$. Impose $\theta=0$ in the matter equations and reconstruct the integrated profile on the initial light ray at homogeneous activation. Then release this constraint, propagate the reconstructed profile and evolve the expansion in response to gravity and matter together. Compare against the same calculation with a quiet initial ray. The triangle stays outside the donor through $\phi=W$ by the [travel time test](../pulse/TRANSFER.md), also checked on the numerical background. The two clocks agree at activation. The endpoint is the background crossing, with no additional spatially varying shift to a constant-field slice.

| Degree 20 | Grid 1 | Grid 2 | Grid 4 |
|---|---:|---:|---:|
| Quiet peak absolute rate variation | 304.685 | 304.797 | 304.822 |
| Quiet rate variation at exit | 282.883 | 282.883 | 282.883 |
| Peak absolute residual / quiet peak | 0.0015492 | 0.00039224 | 0.00009800 |
| Peak absolute initial profile | 92,602 | 93,074 | 93,074 |

The [Gaussian equations](inversion.py) reproduce the earlier shifted-coordinate exponential control $\Delta\simeq3.58228\,10^{-7}$ at exit. The finite calculation also gives this value to the displayed digits. The variation of $R$ from total density agrees with the sum over its stores to within $10^{-10}$ in both runs on all grids used. The fixed point iteration alternates the material evolution and vacuum integrals and checks changes in the arriving primitive. The two integral orientations use the same trapezoids, so their agreement alone is only an implementation check. The [forward solver](experiment.py) evolves the matter without fixing the rate. Its [grid test](check_experiment.py) is sensitive to interpolation error.

In detail, use the conformal time steps, knots and integrating-factor Runge–Kutta stages of [the earlier solver](../memory/memory.py) through transfer exit. Use all characteristic row endpoints as quadrature nodes, with trapezoids in $U,V$ and linear interpolation of $I$ in conformal time within a row. In the forward wall step evolve $D=y-2I$, whose derivative is $(G\beta Y-z)/g$. Reconstruct $Y=g(D+2I)$ before evaluating $\dot C$. In the inverse step evolve the same $D$, with $Y$ fixed by (1) and $I=(y-D)/2$. For the short second-derivative test the code accumulates a difference with zero background marker variation. In the full calculation the initial compensated $X,d$ variations are evaluated after passive decay at activation. These details affect the density test.

## Limits of the linearization

The incident profile is a master variable in a specific normalization. It is not an energy. The required disturbance is extremely large per unit contrast. For instance the comoving metric potential is
$$
 \Psi_c=\bar\Psi-H\bar J/h
 =-\sqrt a K y/6+6a^3 L\beta\Delta+H(C-J_{\rm tot}/h),
$$
where $J_{\rm tot}$ is the equal-time total momentum potential, unrelated to the jump $J$. This follows from $D_{\rm master}+\beta^2-H^2=K/3$. The reconstructed metric has a peak coefficient of order $1.34\,10^6$ at degree 20. Even this one potential requires a contrast much smaller than $7.5\,10^{-7}$ for the corresponding perturbation to be small. Derivatives and other components can be more restrictive. One cannot extrapolate this cancellation to a one-percent marker variation. The ideal profile has a discontinuous second derivative. The numerics test the integrated system without claiming a classical spacetime at that join.

Run the three scripts linked above with the [pinned dependencies](../../requirements.txt) and one OpenBLAS thread, or run the full repository replay. To regenerate the figure, run `python -B figure.py` in this directory with Matplotlib installed.
