# Programming the degree-20 signal at one radius

**The largest contribution here comes from the tangential pressure.** We tested the complete local tensor at one radius in the band fixed by the earlier inverse wave calculation. The time error over the whole cell drops from about 44% to 0.00386% on increasing from 64 to 256 odd frequencies per component. This is an error in the source at the chosen radius. Predicting the expansion error would require spatial propagation and consistent gravitational initial data.

![Tangential pressure compared with the first 64 tones, and relative errors for the full stress from 32 through 256 tones.](clocks.png)

## Reproduction

Run `python -B check_clocks.py` in the pinned environment. The optional [figure script](plot_clocks.py) additionally uses Matplotlib. The [script](check_clocks.py) imports the [original transmission solver](../../checkpoint_2026_12_15/incident/transport.py) and computes the data afresh. Take the earlier rounded marker law with smoothing parameter 0.025 and 800 intervals. Normalize the angular harmonic by $\int Y^2=1$. All quantities are in model units per the normalization of the input wave, with $\kappa_5^2=g_c=1$.

* Use the midpoint of the constrained interval in $x=\arctan r$ on $T=0$, giving $r=4.6865504941$. Interpolate the master displacement and velocity by quintic splines. The required backward cone fits strictly in the observed band. No interpolation of an unknown continuation towards the center enters.
* Evolve the auxiliary vacuum master wave backwards for $b=0.000024$. Use $V=(m+3.75)/\sin^2 x-1/(4\cos^2 x)$ and $Y_j=(\Phi,\Phi_x,\Phi_{xx})$ at $T=-jh$ with $h=b/512$. Apply a centered wave stencil with spatial step $h$ to each component. The potential terms are $VY_j+(0,V'\Phi,2V'\Phi_x+V''\Phi)$. Subtract $h^2$ times these from the sum of the two adjacent values minus the previous time value. Start with the Taylor step through acceleration. Shrink the grid by one point at either end on each step. Use centered time derivatives with the given initial velocity at zero.
* Use $s=(T+b)/b$ and $Q'(s)=s^8(1-s)^8/{\rm B}(9,9)$ on $[0,1]$ and zero outside. This numerical switch has finite differentiability, enough for the cost identity. It differs from the smooth limiting class used for the existence argument. No claim that the numerically rounded receiver data are infinitely differentiable is needed here.
* Form all five [stress coefficients](PRESSURE.md). Extend by zero to length $L=32b=0.000768$, then by the negative copy. A cyclic choice of time origin puts the switch at the start of the stored array. The initial phase test starts $L/4$ before the switch. The cell then extends through $0.000552$ after the end of the switch, beyond the last required interior crossing near $0.000415$. The earlier outer radius near 4.68849 extended by $b$ in optical distance stays below 4.6891. In the [edge example](check_tension.py) the outer correction starts at 4.6895. This leaves room for a narrow quiet gap and a cutoff of the readout before the edge correction. A compatible initial extension may be tapered on the interior side of the band. The spherical history of the donor before the last emission is not assumed known.
* Compare the inverse transform with direct free evolution of the same 256 tones from initial positions and proper velocities. The sampled difference is below $2\times10^{-12}$ of peak. Reversing only those velocities gives relative error greater than 1.3 on the sampled subinterval. Direct evolution here is a local oscillator test.

## Error measurements

Use the integrated squared Frobenius norm over the sphere and sum over the cell, then take the square root. Divide by the same norm of the target. The last column instead uses the largest sampled angular norm outside the switch divided by the largest target norm anywhere in the cell.

| Tones per component | Relative error | Outside / peak |
| ---: | ---: | ---: |
| 32 | 0.87698 | 0.20425 |
| 64 | 0.44272 | 0.15696 |
| 128 | 0.0050810 | 0.0033267 |
| 256 | 0.000038606 | 0.000034589 |

The discrete error agrees with the omitted spectral power after taking the square root. This identity tests normalization. For convergence we independently vary the inherited grid and backward time resolution.

| Receiver intervals | Switch steps | 256-tone relative error | Angular integral of $E_s$ divided by $10^{38}$ |
| ---: | ---: | ---: | ---: |
| 200 | 512 | 0.0000386035 | 2.092634 |
| 400 | 512 | 0.0000386045 | 2.092696 |
| 800 | 256 | 0.0000386065 | 2.092710 |
| 800 | 512 | 0.0000386065 | 2.092712 |

The energy uses the sampled spectrum through the grid cutoff. The 512-tone residual is sensitive to the spatial interpolation, varying by about a factor of two across the three receiver grids at 512 steps. We stop the error table at 256. No continuum error certificate is inferred. The large coefficient depends on gain, dimensions, waveform normalization and duration. It excludes the spare, angular supremum and spatial mass integral. It cannot be read as a viable physical mass.

## A duration test

Hold $L$ fixed and take 256 steps per switch for each duration. Halving $b$ five successive times gives adjacent energy ratios about **163.44, 141.85, 134.06, 130.83, 129.36**. The [predicted limit](COST.md) is 128. The dimensionless combination $b^7\pi^2 f\int E_s\,d\Omega/[L(A^2+3B^2)_{T=0}]$ rises from about 869959 to 1331902, approaching $588107520/437\approx1345784$ for this fixed polynomial. The smaller sharp constant 100800 concerns optimization over other switches. The duration experiment holds the final vacuum field fixed and does not evolve the coupled source and metric.
