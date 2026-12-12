# Two heat laws on the same incident pulses

## A sign problem in the original material model

Use the [earlier 17 donor mixtures](../wave_capture/NUMERICS.md) and dimensionless normalization. The two reference mixtures have factors 0 (center) and 1 (offset). In the original equations, split $r=r_w+r_h$ into primary waves and frictional heat. Before any return,

$$
\dot r_w+4Hr_w=(j-Z)^2,\qquad \dot r_h+4Hr_h=u^2 .
$$

Both start at zero. If only the first reservoir supplies inertia to the moving material and the heat sector contributes no transverse response, the [kinetic coefficient](CURRENT.md) is $K_w=4r_w/3+P$. We omit the calligraphic font here. At donor proper time $s=0.0044$ it is negative on **both** launches. This tests a specified extension to moving material elements. The homogeneous equations by themselves do not define this mode.

| Original run | Interval of negative $K_w$ during launch, in $s$ | $K_w$ at 0.0044 | $K_w+4r_h/3$ at 0.0044 | Estimated heat fraction needed |
|---|---|---:|---:|---:|
| Center | 0.003897 to 0.007323 | −0.00007191 | +0.00003000 | 72.40% |
| Offset | 0.004056 to 0.006433 | −0.00004302 | +0.00005825 | 42.50% |

The last column estimates the maximum of $-3K_w/(4r_h)$ where $K_w<0$ during illumination. It asks how much inertia a fraction of the existing heat would need to supply at unchanged background stress. Equality at the maximum gives zero kinetic coefficient. This diagnostic specifies neither a transport law nor permanent stability. The center base case also has a smaller negative interval between wall times 30.785 and 33.619 after illumination, with minimum about $-1.05\times10^{-9}$. The numbers are numerical estimates.

At first light the coefficient vanishes. In wall time $t$ from first light write $j=\kappa t+O(t^2)$ with $\kappa>0$ from the launched modes. Then $u=b(0)\kappa t^2+O(t^3)$, $D=\kappa t^2/2+O(t^3)$, $B,M=O(t^3)$ and $C=\kappa t^2/4+O(t^3)$. Thus $P=\kappa^2t^3/2+O(t^4)$ and $r_w=\kappa^2t^3/3+O(t^4)$. Both heat laws give $K=(17/18)\kappa^2t^3+O(t^4)$ for the combined coefficient. Its positive leading sign supplies no uniform positive lower bound down to first light.

## Replacing the phenomenological heat sink

In the [heat-line realization](HEAT.md) the scalar stores a weighted memory of its motion at a second endpoint. Add $-3HM/2$ to the old scalar acceleration and $Mu/2$ to the pressure. Use $\dot M=u-3HM/2$ and keep the heat source $u^2$. Both radiation channels move with the same material labels. Their combined $K=4r/3+P+Mu/2$ is positive on the positive-time grids through the tested return window. The separate pieces need not be positive. In particular, $K_w$ itself is no longer a separately movable sector. This does not check the complete perturbation spectrum.

The model keeps the original early classification for all 17 selected mixtures. Twelve crossed the first barrier and reached $H=0$ from below. The other five reversed their field motion before crossing the barrier. The calculation of the latter stops at that reversal. No probability of a bounce follows from this selection.

**The echo moves to a different part of the trajectory.** Below, $T$ is wall proper time measured from the end of illumination. Both choices of $g$ give the same early bounce because $\phi<0.08$ there. The adjustment runs from $\phi=0.08$ to $0.16$.

| Reference | Original bounce $T$ | Heat-line bounce $T$ | Interaction | Heat-line first echo $T$ | Radius at echo | Field at echo |
|---|---:|---:|---|---:|---:|---:|
| Center | 3.6510 | 4.4660 | Base | 28.37794 | 16.52691 | 0.12702 |
| Center | 3.6510 | 4.4660 | Adjusted | 28.37884 | 16.52579 | 0.12747 |
| Offset | 3.6047 | 4.3105 | Base | 31.26363 | 28.45781 | 0.13216 |
| Offset | 3.6047 | 4.3105 | Adjusted | 31.26106 | 28.43533 | 0.13270 |

The mirror is at internal distance 2.5, so the first return is at $\eta=5$ from first light. The original base runs have insufficient conformal time to receive it, under the [earlier basin conditions](../wave_capture/BASIN.md). In the original adjusted runs the echo arrives after the switch. In the new heat-line runs both base histories receive it and both adjusted histories are still switching. The [earlier contraction proof](../first_echo/RETURN.md) and the [density-slope extension](DENSITY.md) use the original heat law and late input bounds. They cannot decide the future of these four new histories.

## The first reflected pulse

Follow precisely the part emitted during illumination. The upper endpoint uses the emission-side limit of the drive. Define $\eta_L$ as the conformal duration of illumination and $R=a_{\rm emit}^{5/2}(j-Z)_{\rm emit}$. On $5\le\eta\le5+\eta_L$, impose $h=s_m R(\eta-5)/a^{5/2}$ for two perfectly reflecting signs $s_m=\pm1$. For the matched control use $s_m=0$, equivalent in this window to a longer reservoir. No heat wave or exterior signal returns to the wall. The latter assumption is a boundary condition, independent of the earlier late-time travel estimate.

The [junction equations](../first_echo/GRAVITY.md) with $j=0$ send $-h$ into the gravitational region. Relative to evolution without incident waves, add $+h$ to $\dot D$, $-h$ to $\dot A$, and $-h^2$ to $\dot H,\dot r_w,\dot r$. Evolve the mass on each side via

$$
\frac{d\mu}{d\eta}=2(1+e-H)s_m^2 R^2 .
$$

Use the full $g_{,\phi}$ terms during the switch. The matched intervals have equal conformal duration, about 0.001794 for center and 0.001792 for offset. Slightly different amounts of wall proper time can elapse. Checks include the gravitational constraint and $\int R^2 d\eta=a_L^4 r_{w,L}$ from the independent emission history.

| Pulse and interaction | Increase in mass parameter per side | $\Delta H$ for + | $\Delta H$ for − | Wave deficit for + | Wave deficit for − |
|---|---:|---:|---:|---:|---:|
| Center, base | 0.032227 | −2.459 × 10⁻⁷ | −2.423 × 10⁻⁷ | 12.201% | 12.176% |
| Center, adjusted | 0.032228 | −2.447 × 10⁻⁷ | −2.436 × 10⁻⁷ | 49.113% | 49.082% |
| Offset, base | 0.044839 | −3.868 × 10⁻⁸ | −3.822 × 10⁻⁸ | 2.083% | 2.079% |
| Offset, adjusted | 0.044841 | −3.861 × 10⁻⁸ | −3.853 × 10⁻⁸ | 21.506% | 21.499% |

Here $\Delta H=H_{\rm mirror}-H_{\rm control}$ and the wave deficit is $1-(a^4r_w)_{\rm mirror}/(a^4r_w)_{\rm control}$ at the common conformal endpoint. The two signs agree in mass increment to the digits shown. The deficit excludes heat, the scalar and gravity. It compares two evolving reservoirs that continue to receive energy. In particular a 49% deficit does not mean a loss of half the wall energy. Both signs give lower $H$ than the control in all four comparisons. All eight reflected histories are still expanding with $H>0.14$ at the stop.

As a scale check, freezing the radius at arrival and retaining just $-h^2$ in the difference of accelerations gives $\Delta H_{\rm direct}=-\int R^2d\eta/a_5^4$. The mean shift over the two signs divided by this estimate is about 0.983 for center and 0.970 for offset in either interaction. This estimate leaves out the feedback of the changing state. It cannot determine the sign-dependent part.

## Reproduction and limitations

[The first calculation](material.py) uses the donor rapidity and integrates the wave and heat densities. It also evolves $M$ as an unused diagnostic for the original law. [Its return calculation](reflection.py) inverts the dense donor solution to integrate in conformal time. [The second calculation](kinetic_independent.py) evolves donor velocity, gravitational mass and comoving radiation energies, with DOP853 and Radau. [Its return calculation](return_independent.py) advances the donor and all three comparison branches together in donor time at two resolutions. The independent runs cover both reference pulses. The 17-case comparison uses two resolutions of the first method and the earlier baseline record.

The maximum discrepancy in the matched changes in $H$ was below $10^{-13}$ in this replay. The comparison tests discretization and implementation. It offers no rigorous numerical enclosure or test of the common physical assumptions. Neither mirror prescription has been derived from the donor. The boundary law for later arrivals, an exterior response and the future of the heat-line solution remain to be investigated.
