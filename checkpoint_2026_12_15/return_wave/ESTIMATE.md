# Well-posedness in the causal region through the first turn

**Claim.** Fix one scalar harmonic of degree $\ell\ge2$, a prescribed post-cutoff background covered by the [ray bounds](GEOMETRY.md), and either a finite internal oscillator reservoir or the rate-100 exponential response. On the part of the two vacuum regions and moving surfaces that can affect the receiver by its first minimum, compatible initial data give a unique linear evolution with continuous dependence. The norm here controls the master fields and their first derivatives together with the finite surface states. It gives no small amplification factor, no uniform estimate over angular degrees or oscillator counts, and no estimate of every curvature component from one derivative of the master field.

## Domain and data

Use the synchronized slice $T=T_i=0$ of the [dust continuation](../../checkpoint_2026_12_14/tensor/PATHS.md), with exterior static time $T$, interior static time $T_i$, and tortoise positions $x=x_*(r)$ and $\chi=\arctan r$ respectively. Write $x_w(T),x_d(T)$ for the receiver and donor and $\chi_d(T_i)$ for the same donor on the other side. Let $T_b$ be the first receiver minimum in exterior coordinates, $U_b=T_b-x_w(T_b)$ and $T_*$ the last qualifying donor time where $T_*-x_d(T_*)=U_b$. Pair the clocks by the same dust event through $T_*$, with $T_i^*=T_i(T_*)$. Use
$$
\begin{array}{lll}
0\le T\le T_* &: &x_d(T)\le x\le x_w(T),\\
T_*\le T\le T_b &: &T-U_b\le x\le x_w(T),\\
0\le T_i\le T_i^* &: & L_*+T_i\le\chi\le\chi_d(T_i),\qquad
L_*=\chi_d(T_i^*)-T_i^* .
\end{array}
$$
The two straight left edges are outgoing null rays. They require no extra incoming data. The ray bounds keep $L_*>0$ and the donor outside the horizon. On this compact region all clock conversion factors on the two shells are positive and bounded with bounded inverses. The master potentials are bounded, including the one in the interior collar. In particular no condition at the center can affect the answer up to the turn.

On each initial interval prescribe a continuously differentiable master field and a continuous static time derivative. At the donor specify the [five states](DONOR.md) and at the receiver the [master and material states](../scalar/MASTER.md), including any varied labels. The master traces, first characteristic derivatives, surface constraints and corner data must agree. Equations (1) and (5) of the donor calculation recover displacement and density. The normal derivative at the receiver obeys its density constraint. For the marker example the wave data are zero, the dust perturbations vanish and the compensated receiver labels have zero initial stress. Quiet data continued from the last direct ray to the synchronized slice give those same data, since no perturbation of the stress occurs before activation.

## Why there is no instantaneous algebraic loop

In either static patch temporarily denote the time and tortoise position by $t,x$, and the master potential by $\mathcal V$. Set $U=t-x$, $V=t+x$, $P=\partial_U\Phi$ and $Q=\partial_V\Phi$. The characteristic system is
$$
 (\partial_t+\partial_x)P=-\mathcal V\Phi/2,\quad
 (\partial_t-\partial_x)Q=-\mathcal V\Phi/2,\quad
 (\partial_t-\partial_x)\Phi=2P .
$$
At a moving edge of speed $v$ the trace derivative is $(1-v)P+(1+v)Q$. The right edge of each patch receives $P$ from the field and supplies $Q$. The left timelike edge of the annulus receives $Q$ and supplies $P$. An outgoing null left edge carries its own $P$ along the edge, beginning at its lower corner.

Collect the surface states in $X$. At each timelike surface let $I$ denote the incident derivatives and $O$ the supplied ones. After the bounded conversions to the chosen clocks the laws have the form
$$
 X'=A X+B I,\qquad O=C X+D I,\qquad \Phi|_{\rm surface}=E X .
$$
These matrices are time dependent. At the dust this follows from (6) and (7) of [the interface law](DONOR.md), with a separate trace on each side. At the receiver (2)–(4) of [the master calculation](../scalar/MASTER.md) determine $\dot Y$ from the incident derivative and the state. The outgoing derivative follows by differentiating $\Phi|_w=Y/g$. The shifted lapse and shift require no derivative of $I$. The material equations add only bounded coefficients for a fixed finite reservoir. Indeed the material energy is positive at cutoff and remains positive by the nonnegative stores, the leakage into the trigger label and the positive trigger threshold during release. The force and potential are continuous with bounded one-sided derivatives on the traversed branches. Split at the finitely many joins and impose continuous state matching. No division by $H$ occurs. This reasoning concerns the bulk without material flux **after** the pulse.

On the overlap of both timelike surfaces the minimum tortoise separation $b_0$ is positive. For example at emission the last direct ray spans more than $(4.699-4.6966)/(1+4.7^2)$ in tortoise position from the donor event to the reception event. The donor moves inward up to the synchronized slice, and thereafter recedes in tortoise position faster than the receiver by the [speed estimates](../../checkpoint_2026_12_14/tensor/PATHS.md). Take exterior time slabs of length $\delta<b_0/2$ with an endpoint at $T_*$. Within such a slab a past ray supplying $I$ cannot hit the opposite timelike surface. The ray and a timelike boundary together could cover at most $2\delta$. It cannot hit its own emitting surface on the same straight leg because the latter is timelike. The interior has no second timelike surface. Its paired slab length is at most a fixed multiple of $\delta$.

## A short-slab estimate

Use a maximum of supremum norms for $\Phi,P,Q,X$ on a slab. Write $D_0$ for the norm of differences at the slab entrance and $N$ for the norm of the differences of two trial evolutions. The following iteration uses the same prescribed background for both.

1. Integrate the first two transport equations using the trial $\Phi$ to calculate the **incident traces only**. They come from the entrance data, so their difference is bounded by $C_1(D_0+\delta N)$.
2. Integrate the surface equations from the entrance using trial $X$ in $AX$ and the newly calculated incident traces. The updated states have differences at most $C_2(D_0+\delta N)$. Evaluate all supplied derivatives and boundary values with these updated states and new incident traces. They obey the same type of bound even when $D$ is nonzero.
3. Fill $P,Q$ by the same transport integrals, beginning at the entrance or at the supplying boundary, with the updated boundary values. Fill $\Phi$ by the last transport equation using updated $P$ and the right boundary trace or entrance data. Each leg has length at most a constant times $\delta$ in the relevant static time. The resulting difference satisfies
$$
 N_{\rm new}\le C(D_0+\delta N).
$$

The constants can be taken independent of the slab for $\delta\le1$, using only bounds on the coefficients, geometry and clock conversions. Compatibility at a corner equates the two starting values on a separating characteristic. The iteration preserves continuity there. For fixed data take $C\delta\le1/2$ to obtain a contraction. For the two fixed points this gives $N\le2C D_0$. There are finitely many slabs up to and including the turn, so iteration gives a finite continuous-dependence bound, possibly very large. The argument uses integrated transport and remains valid at bounded jumps in the time coefficients with continuous states.

For smooth pieces, $(\partial_t+\partial_x)\Phi-2Q$ has zero derivative along $\partial_t-\partial_x$. Its starting value vanishes from the initial gradient or from the right trace derivative with $1+v>0$. Thus the two characteristic derivatives indeed derive from one field. Equivalently integrate the first-order equations around a characteristic rectangle to obtain the same compatibility for continuous data. At the left timelike edge the two prescribed derivatives therefore evolve the field trace with exactly the derivative of the donor trace. Agreement at the initial corner suffices. Higher classical derivatives need appropriately smooth input and compatibility at the corners and joins. The estimate applies to the integrated linear system and does not prove existence of a nonlinear spacetime or identify a physical source of the initial data.
