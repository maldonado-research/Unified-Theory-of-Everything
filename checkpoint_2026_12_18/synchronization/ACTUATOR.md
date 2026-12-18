# A finite clock with a nonlinear response

**Two real oscillators per spatial label and a nonlinear stress law suffice to launch the prescribed outgoing data in one cycle.** The law contains detailed spatial and temporal information. This construction moves complexity into the material. It does not establish that the material occurs naturally. Below we count the signal energy for fixed differential gain. Even this design becomes expensive when the time available to prepare the wave shrinks.

## Extending just the launch data

In the core let $x=\arctan r$, $T$ be static time, and $V$ the potential in $\Phi_{TT}=\Phi_{xx}-V\Phi$. Take one real harmonic with $\ell\ge2$ or a finite sum. The [launch](PREDICTION.md) prescribes $p(x)$ and $-p'(x)$ on the slice $T=0$. Extend the profile behind the sampled band with a smooth cutoff, matching it across that edge, and keep zero in front. Leave room on both sides for a vacuum gap. We need $p\in C^6$ on a compact annulus. The retained algebraic profile meets this condition. The clamped cubic convolved with the order-four kernel is $C^6$ by distributing two and four weak derivatives over the two pieces. The same holds for the continuum [local material rule](PREDICTION.md) because the differentiated scalar equation uses $S'$ and its integrated velocity is $C^6$. The launch uses this velocity and no further derivative of $S$. A smoother kernel is also possible. The following construction is for the continuum data, independent of how derivatives are sampled on a grid.

There is no need to store the backward vacuum evolution of an entire time cell. Write $L_j p$ for the vacuum time derivatives at zero, so $L_0=1$, $L_1=-\partial_x$, $L_{j+2}=(\partial_x^2-V)L_j$. Denote the coefficient of $\partial_x^d$ by $L_{j,d}$. For each $a=0,\ldots,6$ solve the seven fixed Vandermonde equations

$$
 \sum_{i=-3}^3 c_{ai}(x)i^d=
 \begin{cases}
 d!\,L_{a+d,d}(x)/(a+d)!,&a+d\le6,\\
 0,&a+d>6,
 \end{cases}\qquad 0\le d\le6 .
$$

Then $\Phi_-=\sum_{a,i}T^a c_{ai}(x)p(x+iT)$ matches the vacuum solution through six derivatives by Taylor expansion, including mixed derivatives of total order at most six. The shifts are evaluations of a **known function of the material coordinates**. They cannot read other points of an unknown field instantaneously. For $-b<T<0$ use a smooth switch $q=Q(1+T/b)$ constant near both ends, increasing from zero to one. Take $3b$ smaller than the spatial margins. Form the linear metric perturbation $h_-$ from $\Phi_-$ using the two-derivative [reconstruction](../../checkpoint_2026_12_15/scalar/MASTER.md), using the actual derivatives even off shell. Set the angular metric to zero before $-b$, to $q h_-$ in the switch, and to the source-free evolution with the stated Cauchy data after zero, as long as the core remains isolated from returning radiation. Further propagation uses the moving boundaries.

Define the signed source by $S=\delta(G-6g)[q h_-]/\kappa_5^2$ during preparation, zero elsewhere. **Include the off-shell term** $q\,\delta(G-6g)[h_-]/\kappa_5^2$ as well as the [switch commutator](../emitter/PRESSURE.md). Matching the six derivatives makes $S$ at least $C^2$ at zero. Linearized Bianchi on a vacuum background gives conservation through the joins. This is a compact source whose retarded field has the desired data, up to gauge. A spherical support for the signed perturbation is still essential. The identity does not assign the gravitational wave a first-order energy.

## Encoding one cell

Use the [sigma and line action](../emitter/ACTION.md) with its spare oscillator and, if needed, the [modified edges](../emitter/TENSION.md). Replace the countable linear readout by a function $Z(X^I,q_1,q_2)$ of two real oscillator positions and spatial labels only. At each active label take proper frequency $\omega=2\pi/(LN)$, lapse $N=\sqrt{1+r^2}$, and period $L$ in $T$. Here $b<L/4$. Write $\Omega=2\pi/L$, $u=\Omega(T+b/2)$ and take

$$
 q_1=A\sin u,\qquad q_2=B\cos u,\qquad
 E_s=\omega^2(A^2+B^2)/2 .
$$

Use smooth positive amplitudes on the active region, with zero coupling and smoothly tapered oscillator data in the collar. Pick a smooth function $0\le H\le1$ zero below $1/4$, one above $3/4$, with $|H'|\le4$. In the static frame set

$$
 Z=H(q_2/B)\ S\left(\Omega^{-1}\arcsin(q_1/A)-b/2,X^I\right)
$$

for $|q_1|<A$ and zero elsewhere. The target vanishes in open margins near the inverse-sine singularities. During the signal $\cos u\ge\cos(\pi b/L)$, so use $b/L<\arccos(3/4)/\pi$. On the returning branch the second oscillator keeps the readout zero. This realizes exactly one active interval per cycle. Choose the initial slice in the preceding quiet margin. A repeated cycle would require evolving the previous radiation as well.

On identity material coordinates the readout multiplies a zero strain. Its value contributes to metric variation but its oscillator derivative contributes no force. The line energy is constant. The spare pads it to a radial budget. Stress conservation and the invertible material map give the remaining equations by the diffeomorphism identity, exactly as in the earlier action. All phases can be common. Angular information in this existence proof is pre-encoded in the readout, including any preassigned seed. There is no assertion that a free field can distribute these labels from the receiver, or that a general nonlinear medium has a well-posed evolution at finite amplitude. The number of oscillator species is finite. The source remains a continuum.

## A sharp energy cost for bounded differential gain

Fix the background, $L$, the metric extension above, a point with nonzero coefficient $P_0$ of $q''$ at zero in the physical stress, and a gain cap $\|\partial_q Z\|_{\rm op}\le g_c$ from Euclidean displacement to Frobenius stress. The oscillator kinetic terms have unit normalization. Declaring the gain is necessary since scaling the readout could otherwise remove this energy cost. Write $D=\sup_T\|\partial_T S\|$. For any such position readout on free oscillators,

$$
 D\le N g_c\sqrt{2E_s}.
$$

In the ellipse construction put $\epsilon=(b/L)^{1/4}$,
$A=(1+\epsilon)D/(\Omega g_c)$ and $B=\epsilon^2 A$.
At a zero of $D$ one can use a small positive majorant. For $D>0$ the gain squared divided by $g_c^2$ is at most

$$
 \frac{\sec^2(\pi b/L)+(8\pi\epsilon^2)^2}{(1+\epsilon)^2}.
$$

Indeed $\sup\|S\|\le bD$, and the two column bounds give this estimate even away from the orbit. It is below one for sufficiently small $b/L$. The energy is $(1+\epsilon)^2(1+\epsilon^4)D^2/(2N^2g_c^2)$. Thus the lower bound is sharp to leading order. For fixed $b$ one may enlarge the amplitudes to meet the cap.

For the off-shell extension the stress has form $P(T)q''+R(T)q'+W(T)q$ with bounded differentiable coefficients independent of $b$. Uniformly over the switches,

$$
 b^3D=(\|P_0\|+O(b))\,\|Q'''\|_\infty .
$$

This follows by the triangle inequality in both directions and the clamped left data. The sharp infimum of $\|Q'''\|_\infty$ is **32**. With $w(s)=(s-1/4)(s-3/4)/2$, integration by parts gives $\int_0^1 wQ'''=1$ and $\int_0^1|w|=1/32$. The limiting third derivative $32\,{\rm sign}(w)$ has zero zeroth and first moments and gives unit displacement. Its integrated velocity is nonnegative. Extend the resulting switch by constants, compress it into an interior interval and mollify with a nonnegative kernel to approach the infimum with smooth switches.

Consequently at this point

$$
 \boxed{\lim_{b\downarrow0} b^6\inf E_s =
 512\,\|P_0\|^2/(N^2g_c^2).}
$$

Taking the same sufficient radial budget $\rho\ge16N^2\max(\sup_\Omega E_s,\sup_{T,\Omega}\|S\|)$ as [before](../emitter/BUDGET.md) gives the leading infimum of $b^6 M_c/\delta$ at linear order as
$16384\,\kappa_5^2/(3g_c^2)\int r^3\max_\Omega\|P_0\|^2\,dr$.
The upper bound uses the same nearly optimal switch everywhere and smooth radial majorants of $D$, with arbitrarily small integrated excess. The $O(b^{-2})$ stress margin and a thin edge modification contribute no leading term. The lower bound follows by integrating the pointwise estimate at maximizing angles. This is a budget within that design including its padding rule. Spatial derivatives of the coupling, higher derivatives in oscillator space, stored instructions and required preparation accuracy have no charge here. The earlier $b^{-7}$ law fixes a different, linear transducer. Neither exponent is a universal law of gravity.

[Symbolic checks](check_actuator.py) · [What radial support can do](RADIAL.md) · [Timing information](RELATED.md)
