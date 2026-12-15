# A quiet launch with finite internal memory

Does the earlier [small dust effect](../return_wave/NUMERICS.md) depend on replacing an oscillator reservoir with a single exponential filter? Here we propagate both models on the same sequence of grids. The dust changes the response of the local acceleration by about two to nine parts per million in both models. At an earlier event the choice of filter matters more.

## Two comparisons

Keep the [central launch and marker experiment](../pulse/TRANSFER.md). The perturbation is a small angular variation of the marker count with initially compensated physical stores. All derivatives are per unit initial marker contrast. Use either the unshifted $T=6$ reservoir with 16,384 initially quiet oscillators or the rate-100 exponential. Each background evolves with its own response.

**Transfer exit.** For each degree read the perturbation at the first $\phi=W=0.00004$. Both propagation choices still agree by causality. Here $Z$ is the reservoir response and $E_b$ its accumulated comoving work. The percentages are $100(\delta_{\rm finite}/\delta_{\exp}-1)$, applied separately to each derivative. All eight derivatives shown and their exponential counterparts are negative.

| Degree | Finite $\delta Z$ | Change | Finite $\delta E_b$ | Change |
|---:|---:|---:|---:|---:|
| 2 | $-1.161744\,10^{-5}$ | −2.915% | $-1.434969\,10^{-10}$ | −4.255% |
| 12 | $-1.159328\,10^{-5}$ | −2.894% | $-1.434319\,10^{-10}$ | −4.251% |
| 20 | $-1.155220\,10^{-5}$ | −2.859% | $-1.433216\,10^{-10}$ | −4.245% |
| 48 | $-1.125619\,10^{-5}$ | −2.598% | $-1.425262\,10^{-10}$ | −4.204% |

The corresponding **background** changes are only +40.65 and −102.11 parts per million. An [independent homogeneous calculation](UNIFORM.md) confirms the hierarchy for a uniform change of marker count. See the [onset calculation](CROSSOVER.md) for the nonuniform short-time limit.

**First local turn.** In each model compare a pressureless moving donor with continued vacuum using the [same initial geometry](../return_wave/GEOMETRY.md). The first two columns of numbers are finite-reservoir acceleration derivatives at zero expansion, in model units. Each last column is $10^6(D/V-1)$ for the dust and vacuum derivatives in that model. Numerical differences smaller than the resolution test below are left uninterpreted.

| Degree | Vacuum $V$ | Dust $D$ | Finite (ppm) | Exponential (ppm) |
|---:|---:|---:|---:|---:|
| 2 | −0.02327509 | −0.02327490 | −8.149 | −8.149 |
| 12 | +1.71075189 | +1.71073683 | −8.804 | −8.804 |
| 20 | −8.82281807 | −8.82277896 | −4.433 | −4.433 |
| 48 | −50.88996 | −50.88985 | −2.083 | −2.083 |

The sign measures a reduction in the magnitude of a **derivative**. It does not imply that adding dust always slows expansion. The two tables compare different quantities at different events. The results say little about equality of the two trajectories in general. For example the fine-grid dust acceleration derivatives at degree 20 differ across reservoirs by about 0.116 ppm relative to the exponential result. At degree 48 the corresponding difference shifts from 0.173 to 0.078 ppm between the finest two grids. We do not ascribe a resolved physical meaning to all such small differences.

## Equations and clock

Use the [oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md) and the [clock derivation](KERNEL.md). Let $\eta$ be conformal time with $dt=c\,d\eta$, $c=a/4.7$, and $f=cgu$. Use rates $p_j=i(2j+1)\pi/6$ and weights $w_j=40000/[6(10000+|p_j|^2)]$. The exponential control uses one rate $-100$ with weight 100. With primes for background conformal derivatives, write
$$
 U_j'=p_jU_j+f,\quad Z=\operatorname{Re}\sum_j w_j U_j,\quad E_b'=fZ.
$$
Here $U_j=(Y_j+i\pi_j)/\lambda_j$ for the finite reservoir. Let $\chi=\delta\phi$, $A$ be the lapse perturbation, $N=\delta\log n$ and $\zeta$ the clock variation. Differentiating the local proper-time equation and subtracting the phase variation gives
$$
 \zeta'=A+N/3,\quad D_j=\delta U_j-\zeta p_jU_j,\quad
 D_j'=p_jD_j+(g\chi)'-\zeta p_j f,\qquad
 \delta Z=\operatorname{Re}\sum_j w_j(D_j+\zeta p_j U_j).
$$
This form avoids differentiating a sampled kernel. The change of $f\,d\eta$ is $d(g\chi)$ at fixed coordinate endpoints. Slot 7 of the wall variation carries $\zeta$. The [wall equations](../pulse/transfer.py) receive the reconstructed $\delta Z$ in its place on each right-hand-side evaluation and the old filter equation is discarded. The bulk boundary rate and turn readouts do not require that slot. For the exit diagnostic shift each reading by $-\dot B\chi/u$ for $B=Z,E_b$. In particular $c\dot Z=\operatorname{Re}\sum w_jp_jU_j+K(0)f$. Omitting the instantaneous drive in this event correction gives a spurious large sensitivity.

## Discretization and replay

[The solver](memory.py) evolves the background and wall by classical fourth-order Runge–Kutta in rotating variables, applying the exact homogeneous factors between stage times. Join times are found by scalar root searches. Use the seven successive events in [the uniform test](UNIFORM.md). Conformal step limits are $0.00019,0.000009,0.000004,0.0000004,0.000032,0.000012,0.00016$ divided by 1, 2 or 4. Recompute the perturbed equations on the background stages, using the one-sided coefficients appropriate to each segment. Continuous vector fields across the joins require no finite tangent jumps for the original finite model.

A characteristic row spans at most 1, 3, 2, 4, 5, 3 and 18 respective wall steps. We use the [two moving surface scheme](../return_wave/NUMERICS.md) in proper time, with trapezoidal radial integrals and a predictor and corrector. Interpolate the incoming derivative linearly in conformal time within the row. The predicted row uses the previous wall state only in the last trapezoid's boundary elimination, where its contribution to the incoming derivative is multiplied by the square of the column spacing. Use the corrected state for the final traces. The donor starts with no independent perturbation.

[REFERENCE.json](REFERENCE.json) contains 48 runs, with `n=0` denoting the exponential. The finite turn data used direct mode rotations. The exit diagnostics were evaluated separately on the prefix ending at transfer exit. Each background records the number of rows and microsteps, proper join times, final $(a,H,\phi,u,X,d,Z,E_b,T,R_{\rm donor},V_i,t)$, and the exit row, response, work and homogeneous part of $Z'$. Error maxima at joins monitor the Friedmann constraint, oscillator work identity (finite only) and direct projection. The four wave residuals are the outer trace, initial interior trace, linear junction and material constraint. `control=true` denotes vacuum.

For faster replay after the shoulder, [replay.py](replay.py) uses the same discrete tangent with causal convolution. At every half step accumulate the two sources $(g\chi)'$ and $-\zeta f$ with their stage weights. Their kernels are $K$ and $K'$. In each block of 128 half steps, earlier stages in that block are summed directly. Completed dyadic intervals supply their right siblings by convolution. Shared endpoints are counted once. The odd frequencies are exact Fourier bins on a period of 12, allowing a return to individual modes for the shortened last step. [Random source tests](check_history.py) check node values and the returned complex state against explicit rotations. The background always uses explicit rotations.

| Refinement | Rows | Wall steps | Degree 48 dust effect (finite, ppm) |
|---:|---:|---:|---:|
| 1 | 1,791 | 22,774 | −2.084216 |
| 2 | 3,580 | 45,544 | −2.082883 |
| 4 | 7,156 | 91,084 | −2.082556 |

Between the two finest grids the change in each paired dust effect is less than 0.0004 ppm and in each exit comparison less than 0.00001 percentage points. For the finest finite reference, the work mismatch is below $3\,10^{-13}$ and all four wave residuals below $2\,10^{-10}$. The [grid checks](check_grid.py) compare the exponential dust effects to the earlier solver as well. These tests measure internal consistency. They supply no certified continuum error bound. The [prescribed pulse example](HIDDEN.md) shows why time resolution still matters even with exact rotations.

Run `python -B replay.py 20` here for degree 20, or `python -B verify.py --full` at the root for all four degrees and the independent uniform check. There is no conclusion about all angular scales, arbitrary initial waves, nonlinear stability or a measured gravitational signal.
