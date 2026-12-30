# Two incident shear patterns recover a radial fourth moment

**Result.** Fix a known static spherical cloud of circular particles. Allow the population of directions to vary with radius, subject to the symmetry and moment assumptions below. Two prescribed inputs, each with five resolved return components, determine the complete fourth angular moment wherever the density is positive. This is a uniqueness result for exact histories in a linear, five-dimensional experiment at finite cloud mass. It has no angular resolution above the fourth moment.

## The space of unknowns

Use the [left-invariant frame](CONTEXT.md). At every radius take any even probability law on the two-sphere of directions, constant in the angular position in that frame, satisfying $\langle n_i n_j\rangle=\delta_{ij}/3$. The five real trace-free symmetric matrices form a Euclidean space with the Frobenius inner product. Write
$$
 \mathcal C T=\langle nn^\top(n^\top Tn)\rangle,\qquad
 A=N^2\rho u^2\mathcal C,\qquad u=rN_r/N.
$$
The trace of the output is zero. The operator is symmetric and $0\le\mathcal C\le I/3$ by Cauchy–Schwarz applied to $n^\top Tn$. We use the moment including its known isotropic part. The difference of two fourth moments is a completely symmetric trace-free four-tensor $D$ since all its single traces vanish.

The [driven particle calculation](CONTEXT.md) extends by linearity to a matrix of wave amplitudes $H$. Zero mean torque follows from the second moment and the first variation of the second moment from turning vanishes by parity. The radial displacement divided into patterns is $n^\top Qn$ with $Q$ trace-free. Hence its scalar moments vanish by the second moment and its vector moments by parity. The same statements hold for the radial velocity. Even if the eigendirections of $\mathcal C$ vary with radius, the stress closes on these five tensors. All comparisons start with quiet particles. The [energy analysis](ENERGY.md) treats feedback in this sector.

## A finite-mass transmission line

Use the [background](STABILITY.md), set $\kappa_5^2=1$ and write $dx=dr/(N\sqrt F)$, $\Psi=r^{3/2}H$. Work on a regular annulus $0\le x\le L$ with no other matter. Assume smooth bounded coefficients, no horizon, $0<u<1$, and vacuum at the two ports. The mass and the normalization of $N$ are known. In the numerical example the density tapers to zero at the endpoints, which suffices for the same port conditions. No moving shell or exterior wall acts during this experiment. Use the [tensor equation](../../checkpoint_2026_12_18/medium/PROPAGATION.md) with $k=8$. Write
$$
 b=\frac{N\sqrt F}{r}\left(\frac72-2u\right),\qquad
 V=N^2\left[\frac{15}4+\frac{35}{4r^2}+\frac{9M}{4r^4}
             +\rho\left(\frac{2u}3-\frac12\right)\right].
$$
Here $b$ is a derivative coefficient, distinct from the angular weight in the [example](CONTEXT.md). For large real Laplace frequency $s$ define $B=A/(s^2+\kappa^2)$, with $\kappa^2$ the orbital frequency squared including the density term in [STABILITY](STABILITY.md). Suppress transforms and use primes for $x$. The full equation is
$$
 (-\partial_x^2+s^2+V)\Psi=A\Psi-(\partial_x+b)B(\partial_x-b)\Psi . \tag{1}
$$
Indeed the local fourth moment contributes $A$. For the radial part use $C=Nj^2/(Er^2)$ at fixed canonical momentum, $C|_c=NEu$, $C_r|_c=-2(1-u)C|_c/r$. Thus
$$
 (CH)_r|_c=\frac{NEu}{N\sqrt F r^{3/2}}(\Psi'-b\Psi).
$$
In the stress pairing there is one such factor on each side, times $r^3\rho\,dr\,\mathcal C D_p/[\sqrt F E(s^2+\kappa^2)]$ where $D_p=NF/E$. This gives exactly $B\,dx$ after removing the two differentiated waves. Integrating the test derivative by parts gives (1). This argument retains transport across radial gradients.

For a right-going incident amplitude $v$ impose
$$
 \Psi(0)=v+R v,\quad \Psi'(0)=s(-v+R v),\qquad
 \Psi'(L)=-s\Psi(L).
$$
These are characteristic boundary data for the master field. The returned amplitude matrix is $R$. Free propagation across the interval has transmission $e^{-sL}I$. Other exterior impedances need calibration. With flux $Z=\Psi'-B(\Psi'-b\Psi)$ set $J=B(I-B)^{-1}$. For sufficiently large $s$ the inverse exists. Then
$$
 \Psi'=Z+J(Z-b\Psi),\qquad
 Z'=(s^2+V-A)\Psi+bJ(Z-b\Psi). \tag{2}
$$
In particular at a vacuum port $Z=\Psi'$. Poles of $J$ in this elimination alone would not prove a physical instability.

## Comparing two unknown populations

Subscripts 1 and 2 denote two media with the same background. Use incident $v$ in 1 and $w$ in 2. Green's identity for one medium gives $R^\top=R$. For two, subtract the weak equations and keep the port terms. With $\Delta$ denoting 1 minus 2,
$$
 2s\,w^\top\Delta R v=\int_0^L \left[
 \Psi_2^\top\Delta A\,\Psi_1+
 \frac{(\Psi_2'-b\Psi_2)^\top\Delta A(\Psi_1'-b\Psi_1)}{s^2+\kappa^2}
 \right]dx . \tag{3}
$$
No small-contrast approximation is made. At first arrival each derivative on the right gives $-s$. The two terms **add**, even though in forward transmission their leading terms cancel.

Here are details justifying use of the front as an inverse. Put $P=(\Psi-Z/s)/2$, $Q=(\Psi+Z/s)/2$. In $P'+sP$ and $Q'-sQ$ all coefficients multiplying $P,Q$ are strictly proper rational functions of $s$ of order $O(1/s)$ by (2). They have continuous causal kernels with bounded first derivatives on compact positive time strips, including one-sided limits at zero. This follows by expanding $J=A(s^2 I+\kappa^2 I-A)^{-1}$ in inverse powers and dividing time monomials by factorials. Integrate from 0 for $P$ and from $L$ for $Q$, using $P(0)=v,Q(L)=0$. Each interaction contributes a bounded time convolution, a signed spatial integral of length at most $L$ and the light travel delay of that segment.

In detail, a path with $j\ge1$ interactions has total delay at least $x$. Its contribution after the delay is bounded by $(C L)^j t^{j-1}/(j-1)!$ on any fixed time window, with $C$ enlarged for the two paths at each step. The same expansion holds for $\Psi'/s$ using (2). Thus after removing $e^{-sx}$ the fields $\Psi,\Psi'/s$ have prompt coefficients $v,-v$ and bounded causal tails. Kernels may be taken measurable in position. The proof only needs bounded tails. The factor $s^2/(s^2+\kappa^2)$ also has unit prompt coefficient and a bounded tail. Applying (3) and inverting $2s$ times the difference consequently gives, for $0<t<2L$,
$$
 2\partial_t(w^\top\Delta R v)(t)
 = w^\top\Delta A(t/2)v+
 \int_0^{t/2}\mathcal K_{wv}(t,x)[\Delta A(x)]\,dx . \tag{4}
$$
The factor two in the integrand's prompt term cancels the Jacobian of $t=2x$. The bounded linear map $\mathcal K$ may depend on both media. $R(t)$ denotes the impulse response. For a launch with first nonzero derivative of order $n$ at onset, differentiation $n+1$ times deconvolves the launch up to a scalar Volterra operator with nonzero diagonal, provided the pulse is sufficiently smooth on the right. This argument needs continuous time records and known time zero.

## Two inputs are sufficient

Choose the incident trace-free matrices
$$
 T_0=\operatorname{diag}(-1,-1,2),\qquad T_2=\operatorname{diag}(1,-1,0).
$$
Take all five independent $w$ for each. The two images $D:T_0,D:T_2$ and the trace condition determine every $D_{ijaa}$ (no sum on $a$). For example $D_{ij33}=(D:T_0)_{ij}/3$ and $D_{ij11}=((D:T_2)_{ij}-D_{ij33})/2$. Every tuple of four indices in three dimensions has a repeated index. This recovers every entry by symmetry. The same inversion applies to the weighted difference $\Delta A$. For each fixed pair $ij$, the squared norm of the three diagonal entries equals the sum of squares of their contractions with the two **unit** diagonal inputs. Each ordered four-tuple occurs through one of six choices of repeated pair. Summing gives the conservative bound
$$
 \|D\|_F^2\le 6\left(\|D:T_0/\sqrt6\|_F^2+\|D:T_2/\sqrt2\|_F^2\right).
$$
More precisely, [exact Gram matrices](check_inverse.py) for the nine trace-free quartics give squared singular values $3/14,3/7,1/2,3/5$ with multiplicities $3,2,3,1$. The condition number $\sqrt{14/5}$ controls the angular step only.

If both returns agree for these two inputs, (4) and this fixed bounded inverse imply $\|\Delta A(z)\|\le C\int_0^z\|\Delta A(x)\|dx$ almost everywhere. Grönwall gives equality of the weighted matrices, hence of the fourth moments wherever $N^2\rho u^2>0$. Small weight makes division poorly conditioned. Even perfect reconstruction cannot distinguish the [sixth-order pair](CONTEXT.md), whose entire linear operators coincide.

## Why one fixed pattern cannot suffice in general

For any fixed nonzero incident pattern $T$, choose a nonzero completely symmetric trace-free $D$ with $D:T=0$. Such a tensor exists since the harmonic quartics in three variables have dimension nine and the output space has dimension five. Starting from uniform directions, use the multiplier
$$
 1+\epsilon(r)D_{ijkl}n_i n_j n_k n_l
$$
with $\epsilon$ sufficiently small, supported on a positive-density patch. This is positive, even, and preserves all moments through order three. The new fourth moment differs by $8\epsilon D/315$. Indeed the uniform eighth moment is the sum of pair contractions divided by $9!!$ and only $4!$ pairings survive tracelessness. Both operators act as $2/15$ on $T$ at every radius. The whole spatial line spanned by that pattern is invariant, including the flux, so *every* time history in that one polarization produces identical signals in all channels. Thus two are minimal among fixed incident patterns with full return readout in this class. This does not constrain time multiplexing different patterns into a single experiment.

## Forward cancellation

For scalar eigenchannels with constant eigenbasis let $T=e^{sL}\Psi(L)$ for unit incidence. Test the difference with unit incidence from the right in medium 2. The same integration by parts gives (3) with $2s e^{-sL}\Delta T$ on the left and opposing incident waves on the right. At large $s$,
$$
 \Delta R = \frac1s\int_0^L e^{-2sx}\Delta A(x)[1+O(1/s)]\,dx,\qquad
 \Delta T = \frac1{2s^3}\int_0^L \Delta A(\kappa^2+b^2-V)\,dx+O(s^{-4}). \tag{5}
$$
For the second expansion eliminate $Z$ from (1) to obtain
$(1-B)\Psi''=(s^2+V-A-(Bb)'-b^2 B)\Psi+B'\Psi'$.
The $-A$ cancels $s^2B$ at leading order, leaving $\Psi''/\Psi=s^2+V+O(1/s)$ for smooth coefficients. More explicitly, integrate the Riccati equation for $\Psi'/\Psi$ from the outgoing end. Subtract $\mp(s+V/(2s))$ for the right and left movers respectively. The remainder obeys an integral equation with damping $2s$, forcing $O(1/s)$, end mismatch $O(1/s)$ and a quadratic remainder. On a ball of radius $C/s$ this is a contraction for large $s$, giving error $O(s^{-2})+O(e^{-2sd}/s)$ at distance $d$ from that end. Normalization at the incoming ports then gives $e^{sL}\Psi_1\Psi_2=1+O(1/s)$. In the two derivative factors the product of the shifted slopes is $-s^2-V+b^2+O(1/s)$ plus bounded end layers of integrated size $O(1/s)$. This proves (5). These are large positive Laplace parameters at fixed geometry, outside the regime of a monochromatic resonance.

See [exact angular and flux checks](check_inverse.py) and [the two-port experiment](EXPERIMENT.md).
