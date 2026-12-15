# Prepare a wave, then let both shells evolve

On the central spherical trajectory choose the exponential material memory at rate 100 and the [rounded trigger](../causal/GATE.md) with width parameter $0.025$ and polynomial kernel $315(1-z^2)^4/256$ on $[-1,1]$. This kernel has three continuous derivatives. It is a finite-regularity test, distinct from the smooth flat kernel in the existence proof. Set the end of observation to $0.00080$ receiver time units after activation. This passes saturation before the next material join. Quantities are linear coefficients per unit initial marker contrast in the convention of the [receiver inverse](../causal/INVERSE.md).

## What was reproduced?

The [solver](transport.py) takes a prescribed *zero* expansion contrast and works backwards to two functions inside the donor at its last emission. The forward solver receives only the Cauchy position and velocity on the required band, the model, and the initial material and geometric data. It solves for both incident waves at the dust, then for the arriving wave and expansion contrast at the receiver. It is free to return a nonzero rate. The control uses the same marker without the incident wave. Define the residual as the largest absolute rate contrast on the sampled interval divided by the corresponding peak in the control.

![The initial master velocity in the core and the rate residual for four grids.](preparation.png)

The figure uses angular degree 20 and the extra quiet continuation of [the preparation](PREPARATION.md). The time derivative is with respect to the interior static clock. The left edge of the graph ends where the unconstrained inner continuation starts. The residual axis is logarithmic. [Figure code](figure.py) uses Matplotlib.

| Time intervals | Residual in ppm | Relative peak error in integrated arrival | Least initial quadratic energy |
|---:|---:|---:|---:|
| 100 | 107.90 | 0.00006970 | 0.0087190 |
| 200 | 26.97 | 0.00001742 | 0.00871968 |
| 400 | 6.742 | 0.00000436 | 0.00871986 |
| 800 | 1.686 | 0.00000109 | 0.00871990 |

The quiet peak is about $3.61046\times10^{-5}$ in model units. Reversing the velocity while keeping the displacement fixed on the 200-interval grid leaves a residual ratio of **1.000008**. The sign and phase of the input matter. The observed reduction by about four under grid doubling is consistent with second-order convergence of the integral method. It is neither a measured signal nor an error enclosure.

## Cost and freedom in the initial wave

With the interior clock set to zero at the last emission, the sampled band covers radii $4.68462$ to $4.68849$. The moving dust radius exceeds $4.6941$ during the required crossings. At degree 20 the peak displacement on the band is about $9.137\times10^{-4}$ and the peak magnitude of its time derivative is about $12.17$. The prepared pulse must be in place before the receiver could have sent a post-cutoff instruction [by causal propagation](DELAY.md).

The [minimum](MINIMUM.md) includes the unseen inner data. For degree 20 and 800 steps, extending the quiet front backwards gives an excess of about $1.624\times10^{-8}$ if its inner tail is optimized. To avoid subtracting two nearly equal full energies we use the short null side plus the static tail minus the static endpoint cost. This difference is much smaller than the grid variation of the full energy. Its scale is stable across the three finest grids.

We also solved the unrestricted minimum problem numerically. Starting at the corner of the two final null sides, we integrated the regular static branch along the free side and solved the wave equation backwards between the sides. This gives the **finite-energy** optimum. Its one-sided initial velocity at the outer edge is about $0.009815$, unlike the quiet continuation. On the finest grid its energy evaluated on the spatial slice agrees with the flux formula to $3\times10^{-12}$ relative, and its replay leaves 1.686 ppm. Both evaluations use the same computed traces. The agreement tests a conservation identity, not accuracy to twelve digits. Interpreting the weak optimizer itself as a smooth spacetime would require more regularity.

| Degree | Quiet peak | Residual at 400 intervals, ppm | Least quadratic energy at 800 intervals |
|---:|---:|---:|---:|
| 2 | $7.9552\times10^{-7}$ | 6.728 | 97.2749 |
| 20 | $3.61046\times10^{-5}$ | 6.742 | 0.00871990 |
| 48 | $1.96303\times10^{-4}$ | 6.742 | 0.000288407 |

This positive master-field functional depends on the harmonic and its normalization. The large numerical spread is not a comparison of physical source masses. Under a rescaling of the initial marker coefficient it scales quadratically. The separate [stress calculation](SOURCE.md) scales linearly with small source amplitude for a fixed switch.

## Implementation

The [receiver integrator](receiver.py) initializes at the earlier activation state, then evolves the spherical solution, material variations and dust geometry on common outgoing rays. It uses the adaptive eighth-order DOP853 method with relative tolerance $2\times10^{-12}$ and absolute tolerance $2\times10^{-20}$. The perturbed exponential filter in receiver proper time obeys $\dot{\delta Z}=100(\delta u-(\delta Z+ZN/3)/c)$ with $c=a/4.7$. The convolution uses six-point Gauss quadrature on each nonconstant polynomial segment.

On triangles and strips we use successive substitutions with cumulative trapezoid quadrature in the actual null labels. The two faces of the dust share proper time. Its five equations use fourth-order Runge–Kutta with cubic interpolation. The rectangular arrays also store points outside the needed triangles. Differences of cumulative sums cancel those prefixes in exact arithmetic. Iteration stops on a relative change of $2\times10^{-13}$ for the individual wave integrals and at most $2\times10^{-10}$ for the coupled inputs. Nonconvergence raises an exception. The forward path starts with the two initial data via D'Alembert's formula. An auxiliary integration of the outgoing derivative checks the initial step. We evaluate energy with Simpson quadrature, using [rational bounds](STATIC.md) for the static slope at the supplied radii. The solver uses no expansion-rate divisor at a turning point.

[Stored readings](REPLAY.json) are compared in the [degree-20 test](check_transport.py) and [other angular tests](check_angular.py). Run both from this directory with Python, assertions enabled, and the [pinned dependencies](../../requirements.txt). The [full replay guide](../../docs/VERIFICATION.md) includes inherited tests. The paths share equations and software. Independent implementation and scientific review remain desirable. These tests cover only the early interval. They do not simulate the production, entropy dynamics or later evolution of a physical source.
