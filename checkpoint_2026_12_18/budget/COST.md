# Full pulse, finite switch and gravitational timing

The earlier [mass test](../synchronization/MASS.md) used the central part of the pulse to avoid assuming anything about unseen data. Here we specify those data and integrate the source through the whole preparation. Even a pulse that is quiet after launch can require matter outside the radii probed by the receiver.

## Two preparations of one observable band

Work in one copy of the five-dimensional model with unit AdS radius and $\kappa_5^2=1$. Use the [degree-20 local material prescription](../synchronization/PREDICTION.md), $\epsilon=0.025$, a peak-one zonal harmonic and 800 receiver intervals. Write $x=\arctan r$, $f=1+r^2=N^2$. The width $W=0.00016202657689724$ is the local ray speed times the activation scale at the first label. The front is $x_F=1.36065668735$ and the last sampled label is $x_L=1.36048811290$.

Continue the same local material equations to $x_L-\eta$. Multiply the displacement by the beta CDF $I_{(x-x_L+\eta)/\eta}(7,7)$ clipped to its constant extensions. Use zero ahead of the front and impose velocity $-p_x$ on the entire resulting profile $p$. The continuum data match through six derivatives. The spline in [the code](pulse.py) only evaluates the first few jets numerically. This completion changes no initial data in the domain needed for the original early forward test. The time switch on $-b\le T\le0$ is $q=I_{1+T/b}(9,9)$. Prepare the vacuum continuation with the [changed metric, $c=1$](../synchronization/DESIGN.md), switched once. Keep the preparation cone inside the vacuum gap before emission and prescribe a common start across the matter.

| Preparation | Duration $b$ | Tail $\eta/W$ | Clock period $L$ in core time |
|---|---:|---:|---:|
| A | 0.000024 | 0.16 | 0.000768 |
| B | 0.000060 | 0.40 | 0.001920 |

Both use $L=32b$ and the same release time. The comparison changes **both** the time and the radial extent available. The speed lower bound does not depend on the period. Choosing the longer period for A as well would only reduce its readout overhead.

## How the stress is computed

Solve the scalar master equation backward for $s=-T$ in the static vacuum core. Set $A=\Phi$, $C=\Phi_T+\Phi_x$, $V=(437+15/4)/\sin^2 x-1/(4\cos^2 x)$. Then
$$
 (\partial_s-\partial_x)A=-C,\qquad
 (\partial_s+\partial_x)C=VA,\qquad (A,C)_{s=0}=(p,0).
$$
Advance both equations and their first two spatial derivatives by trapezoids along opposite characteristics with mesh $b/n$. Solve the local two-by-two equations in derivative order. The determinant is $1+(b/2n)^2V$. A zero halo covers both moving edges. Use $U=A/(2r^{3/2})$ and $U_T+U_x+fU/r=(C-fA/(2r))/(2r^{3/2})$ to avoid cancellation. In Eq. (2) of [the stress derivation](../synchronization/DESIGN.md) include the time-space components in $Q$ and use
$$
 S=P q''+Q q',\qquad S_T=P q'''+(P_T+Q)q''+Q_T q'.
$$
The second line is evaluated by the same linear operations acting on $A_T=C-A_x$, $C_T=C_x-VA$. This is the vacuum commutator during the switch. The vacuum continuation and the finite-jet off-shell construction would generally have different bulk sources. The signed source is conserved by linearized Bianchi and has zero static energy density.

At fixed radius write $H=\sup_{T,\Omega}\|S\|_{\rm F}$ and $D=\sup_{T,\Omega}\|S_T\|_{\rm F}$ in the static orthonormal frame. For rows $(R,B,T_1,M,j_r,j_A)$ of either tensor use the [addition theorem](../synchronization/DESIGN.md). The squared norm lies below the largest of
$$
 R^2+3(B-kT_1/3)^2+2j_r^2,\quad
 (2k/3)(M^2+j_A^2),\quad 2k(k-3)T_1^2/15
$$
at every angle. The first is attained at the pole. Use that first value as a lower test and the maximum as an upper test before taking time suprema. The [static support calculation](DEC.md) separately tests the dominant energy condition for every observer, angle and both signs of the marker, with $p_r=0$, $p_t/\rho=r^2/(3f)$ at leading order. It imposes no oscillator dynamics.

## A finite upper construction for bounded gain

Use the [two oscillator readout](../synchronization/ACTUATOR.md) at unit kinetic normalization, with gain $\|\partial_q Z\|_{2\to{\rm F}}\le g$ on position space. Write $\omega=2\pi/L$ in coordinate time, $\alpha=\pi b/L$. Proper frequency is $\omega/N$. For free oscillators of total signal energy $E$ per label, the speed bound gives $D^2\le2f g^2\sup_\Omega E$. The design imposes the additional margin $\rho\ge16f\max(\sup_\Omega E,H)$. The coefficient 16 is a design choice.

Let $q_1=A_1\sin\theta$, $q_2=A_2\cos\theta$, $\theta=\omega(T+b/2)$, and choose
$$
 A_1=\frac{D}{g\omega\cos\alpha},\qquad A_2=\frac{H}{g\cos\alpha}.
$$
Take a smooth increasing gate $\chi$ from zero at $-\cos\alpha$ to $\pi/2$ at $\cos\alpha$, constant outside and with $\chi'\le1/\cos\alpha$. Such a gate exists by smoothing a slightly shorter ramp since $\pi/4<1$. Set
$$
 Z=\sin(\chi(q_2/A_2))\,S\big(\omega^{-1}\arcsin(q_1/A_1)-b/2,r,\Omega\big).
$$
Use the zero extension at $|q_1|\ge A_1$. The target vanishes in a neighborhood of the inverse-sine singularities. On the intended branch the gate is fully open during the pulse and it closes on the return. Wherever the first derivative can be nonzero, $|\cos\theta_{\rm inverse}|\ge\cos\alpha$. The column norms are at most $g\sin\chi$ and $g\cos\chi$, so the operator norm is at most $g$ even off the orbit.

Use smooth positive radial majorants with arbitrarily small integrated excess, a spare oscillator and a quiet taper as in the [line action](../emitter/ACTION.md). The readout multiplies zero strain on the prescribed background. It affects the stress through metric variation and leaves the oscillators free there. Choose initial data in the preceding quiet interval. Spatial programming, phase accuracy and the maintenance of the prepared state are unpriced.

Thus the minimum padded density is bracketed by
$$
 \rho_-=\max(16 f H,8D^2/g^2),\qquad
 \rho_+=\max\left(16 f H,\frac{8(D^2+\omega^2H^2)}{g^2\cos^2\alpha}\right).
$$
Since $S$ vanishes at both ends, $H\le bD/2$. The ratio is at most $(1+\alpha^2)\sec^2\alpha=1.01943234$ for $L=32b$ wherever the lower value is positive. This continuum inequality concerns exact $H,D$. It does not bound time sampling errors. If the period is free to grow indefinitely, the lower coefficient is an infimum even at fixed $b$ under these assumptions.

## What fits in the budget?

Let $\delta$ denote the fractional marker amplitude. Integrate densities by $\mathcal I[\rho]=(2/3)\int r^3\rho\,dr$ for the mass parameter. The static DEC and padded oscillator models are alternative requirements. The table gives estimates per $|\delta|$ at fixed unweighted gain $g=1$, with $n=480$.

| Requirement | A | B | A / B |
|---|---:|---:|---:|
| Static DEC, both signs | $2.762\times10^6$ | $7.497\times10^5$ | 3.68 |
| Margin $16fH$ alone | $1.196\times10^9$ | $3.246\times10^8$ | 3.69 |
| Clock lower estimate | $1.595\times10^{26}$ | $1.369\times10^{24}$ | 116.48 |
| Clock construction | $1.611\times10^{26}$ | $1.383\times10^{24}$ | 116.48 |

The lower-to-upper comparison A/B still exceeds 115 numerically. For A the new clock lower estimate exceeds the [interior-only lower estimate](../synchronization/MASS.md) by about 11 times. The static estimate here assumes a more restrictive spherical stress than did that earlier general bound.

For a positive donor jump the core contribution must remain below $\mu=9.39599058433817$. As a comparison, allocate one percent of $\mu$ to the cloud, $M_*=0.09395990584$. This is an illustrative choice, with no error theorem attached. Solve for the amplitude that would use this allocation at first order.

| Model | A | B |
|---|---:|---:|
| Static DEC | $3.40\times10^{-8}$ | $1.25\times10^{-7}$ |
| Fixed unweighted unit gain | $(5.83$ to $5.89)\times10^{-28}$ | $(6.79$ to $6.86)\times10^{-26}$ |
| Fixed canonical unit gain | $(2.415$ to $2.427)\times10^{-14}$ | $(2.607$ to $2.620)\times10^{-13}$ |

The normalization matters. If the action has weight $z=|\delta|$, physical stress is scaled by $z$ and canonical oscillator displacement by $\sqrt z$. Thus $g_{\rm phys}=\sqrt z\,g$. For the last row solve
$$
 \mathcal I\!\left[\max\left(16zfH,\,8z^2D^2/g_{\rm phys}^2\right)\right]=M_*
$$
and similarly for the upper construction. The code uses bisection with the pointwise maximum inside the integral. Fixing canonical gain as $z$ varies changes the unweighted design. Uniform perturbative control of this family has not been proved. None of the three rows gives an observable amplitude or includes second-order wave energy.

## Can one offset fix the timing?

Take each upper density shape, interpolate $r^3\rho$ by shape-preserving cubics, normalize it to $M_*$ and solve the [exact spherical problem](STATIC.md) with $p_r=0$. This is a separate background diagnostic. The imposed shapes need not be the source computed on that new background. Retune the donor rest mass at fixed emission radius, proper speed and exterior mass. Compute [the required initial labels](TIMING.md) for each of the 801 original receiver times.

Let $s=(x_0(0)-x_0(t))/W$ and $y=(x_{M_*}(t)-x_0(t))/W$. The smallest uniform error after a constant correction is half the range of $y$. After correcting both offset and scale, minimize half the range of $y-ms$ over slope $m$. The minimizing intercept is the midpoint of the resulting range. A separate linear program verifies all four discrete minima.

| Shape | First label | Last label | Best offset error | Best offset and scale error |
|---|---:|---:|---:|---:|
| A, static | 148.845 | 228.222 | 39.689 | 2.445 |
| A, clock | 148.845 | 232.926 | 42.041 | 1.218 |
| B, static | 148.845 | 233.341 | 42.248 | 0.952 |
| B, clock | 148.845 | 235.768 | 43.461 | 0.235 |

All columns are **parts per million of the initial radial width** in $x$. A positive label shift means launching farther out to keep the arrival fixed. Holding the front fixed instead delays it by about $1.145\times10^{-7}$ in wall proper time. The first shifts agree to displayed precision because very little of these profiles lies ahead of the nominal front. These are coordinate comparisons at fixed receiver times. The [earlier 0.386 ppm](../synchronization/PREDICTION.md) is a fraction of an expansion signal. Comparing those numbers as if they represented the same measurement would be incorrect.

## Checks and scope

- [Independent evolution and time derivatives](check_pulse.py) compare six stress components to the older shrinking-domain solver, test time derivatives by centered differences and change the tail outside the causal band.
- [Angular bounds](check_envelope.py) test both profiles at 240 steps. [Full integration](check_budget.py) at 120, 240 and 480 steps gives changes below 0.11% from coarsest to finest and 0.022% over the last refinement in the four mass estimates. Doubling or halving the 1600 material samples per reference width has negligible impact on the sampled clock lower value at 240 steps.
- [The scan](check_scan.py) reproduces [17 tail lengths](tails.csv) at 200 steps at duration A. The static minimum among these samples occurs at $0.10W$, the clock minimum at $0.16W$. These are discrete comparisons. Other switches, gauges before switching and material laws could change them substantially.
- The mesh studies estimate convergence. They give no interval enclosure for the evolved stress or integrated mass. Even exact spherical timing leaves [a change in the vacuum potential](SOURCES.md), perturbations within matter, and the changed angular junction laws to calculate. If the support mass scales linearly with amplitude, its effect on the linear angular response enters at mixed second order.
