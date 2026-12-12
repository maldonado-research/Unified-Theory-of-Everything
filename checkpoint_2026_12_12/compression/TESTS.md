# What the two calculations test

All numbers use the dimensionless normalization of the [earlier launch calculation](../wave_capture/NUMERICS.md). Time $t=0$ is the **end** of illumination in wall proper time. The background obeys the homogeneous junction equations. The spatial calculation holds the metric fixed. These are different tests.

## Compression in the previous model

For each reference pulse and each interaction (base or adjusted), take the earlier heat-line solution at $t=1,5,25$. These are 12 labeled samples. At 1 and 5 the two interactions agree for a given launch. Perturb the divergence by one in one spherical harmonic at a time, with all five local state perturbations initially zero. This normalized response is the momentum-impulse limit. It allows the endpoint slope to jump at the initial corner, as for a retarded wave. It does not hold that slope fixed. The [front proof](FRONT.md) uses smooth forcing to avoid any initial corner.

Integrate the [time-dependent linear system](EQUATIONS.md) for $\Delta t=K a^2/[C^2\ell(\ell+2)]$ using the starting coefficients for the duration only. At all 12 starts $K>0$ and $C\ne0$. At high degree $\ell$ the final divergence approaches $\exp(-1)=0.36787944\ldots$ over this short time. The approach can be slow.

| History at time 25 | 1,024 | 8,192 | 65,536 | 524,288 |
|---|---:|---:|---:|---:|
| Center, base | 0.351911 | 0.367628 | 0.367876 | 0.367879 |
| Center, adjusted | 0.005680 | 0.361076 | 0.367773 | 0.367878 |
| Offset, base | 0.355609 | 0.367687 | 0.367876 | 0.367879 |
| Offset, adjusted | 0.181583 | 0.364701 | 0.367829 | 0.367879 |

[The primary integration](modes.py) evolves $\delta\theta$ with analytic derivatives. [A second calculation](harmonic_independent.py) evolves $K\delta\theta$ with complex-step derivatives and the separate donor solver. The maximum absolute difference across 48 final values was below $10^{-9}$. The second calculation also tests the [first correction](CORRECTION.md). At the highest degree its relative error in the correction coefficient was below $3\times10^{-6}$. These are mathematical probes of the continuum. No material cutoff was measured. These scalar modes differ from the [HDblast tensor test](ARCHIVE.md) even at the same angular order.

## The finite-response alternative

The [new law](RESPONSE.md) replaces the internal waves after a chosen time. It has no delayed reflection. Before the change use the original heat line with unit heating coefficient. At the change keep $a,H,\mu,\phi,u,r,D,M,A$ continuous. The total material energy $r$ fixes the budget. Test $x=0$ and $x=\pm\sqrt r\,e_i$ for each of three unit axes, so the response initially carries either zero or half of $r$. The rest is assigned to $\rho$. All start with the same total energy for a given history. Pressure, the scalar force and their derivatives can jump. No time or assignment is selected by microscopic physics. The switch is a comparison of initial values for different models, not a mechanism for converting waves into local matter.

After illumination the mass parameter $\mu$ is constant. With $e=V+u^2/2+r$ and the new $K=r+p$, advance
$$
\dot a=aH,\quad H^2=e(2+e)+\mu/a^4-1/a^2,\qquad
\dot H=a^{-2}-2\mu a^{-4}-3(1+e)(u^2+K).
$$
Use the acceleration equation through a zero of $H$. The constraint is a check. A bounce means an upward crossing of $H=0$. A second, downward crossing means that contraction resumes. Stop at $a_\dagger=\sqrt{2\mu}$ approached from above while contracting.

### First control at the end of illumination

For each of the 17 selected base mixtures, transfer immediately at $t=0$ with $x=0$. As in the earlier study, end a failed first attempt when the scalar velocity first reverses below the barrier. The same five reverse early. The 12 cases that previously bounced now reach $a_\dagger$ while contracting with no intervening bounce detected. No inference about later attempts is made for the five stopped cases. This comparison changes the carrier, stress and memory law together. It cannot isolate a unique cause or show that all causal models suppress bounces.

### Vary the time and the response state

The center and offset launches are factors 0 and 1 respectively. For each start time test both launches, both interactions and the seven stated preparations. The input histories agree between interactions up to that time. The adjustment starts later at $\phi=0.08$.

| Start time | Brief expansion, center | Brief expansion, offset | Total with a bounce | Reached $a_\dagger$ contracting |
|---|---:|---:|---:|---:|
| 1 | 0 of 14 | 0 of 14 | 0 of 28 | 28 |
| 2 | 2 of 14 | 10 of 14 | 12 of 28 | 28 |
| 2.5 | 14 of 14 | 14 of 14 | 28 of 28 | 28 |

Every detected bounce was followed by a downward crossing. At time 2 the center case bounces only with the positive third-axis preparation in either interaction. Both the sampling and the paired runs are deliberate choices. There is no probability measure over them.

For $x=0$ the time-1 runs have negative peak $H$ of about $-0.002567$ and $-0.002337$ respectively. They reach the stop at about 8.429 and 8.538. With transfer at 2, the center base case still has negative peak $H$ while the offset base case crosses zero near 4.585 and 5.269. With transfer at 2.5 both base cases briefly expand, between about 4.302 and 6.371 for center, and 4.150 and 6.649 for offset. Further pairs of runs with $x=0$ bracket changes in the sign of peak $H$ for both interactions, at starts 2.098 and 2.100 for center and 1.957 and 1.959 for offset. The brackets give no uniqueness or monotonicity theorem.

### Why this stopping radius matters

For $\mu>0$, $H_\dagger<0$ and $a\le a_\dagger$, the geometric part $a^{-2}-2\mu a^{-4}$ is nonpositive. Since $K>0$ and $e\ge0$, $\dot H<0$. Hence there can be no further bounce while these equations and their domain hold. This is a conditional implication of exact data. The trajectories reaching the threshold were checked numerically.

One can also bound time under a formal continuation. Because $\dot e=-3H(u^2+K)$ and $0<K<2r$ for $r>0$, a nonnegative potential implies
$$
 e_\dagger\le e\le e_\dagger(a_\dagger/a)^6 .
$$
Set $c=e_\dagger(2+e_\dagger)=H_\dagger^2+1/(4\mu)$. Then $\dot a^2\ge c a^2+\mu/a^2-1>0$. The integral of the inverse speed to zero radius is bounded by
$$
\int_0^{\sqrt{2\mu}}\frac{a\,da}{\sqrt{ca^4-a^2+\mu}}
=\frac{\operatorname{asinh}(w)+\operatorname{asinh}(1/w)}{2\sqrt c},
\quad w=2\sqrt\mu\,|H_\dagger| .
$$
At any positive lower radius in a finite time interval, the bound on $e$ controls $u,r,x,H$ and hence $\phi,D,M$ by their evolution equations. The positive free remainder cannot vanish during contraction. These homogeneous equations have no blowup at a positive radius under those assumptions. A horizon, a breakdown of the effective law or a change in incident conditions would require separate analysis. We do not claim a singularity in a physical spacetime.

### Checks and limits

[The first solver](finite.py) evolves total $r$ and the three unscaled coordinates at two resolutions. It monitors the gravitational constraint, the nondecreasing quantity $a^4\rho$, the cone and the crossing events. [The second](finite_independent.py) evolves $a^4\rho$ and $a^2x$ and checks the total energy separately. It reproduces the four principal time-1 trajectories with zero initial response, including 24 snapshots and derivatives of the pressure computed by complex steps. It also checks the specified later starts for zero initial response. The two solvers agreed on the four stop times to within $10^{-8}$. The 17 immediate transfers and the full set of varied initial coordinates use the first solver at two resolutions. The runs do not give validated numerical enclosures or physical evidence for the switch.
