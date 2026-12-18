# Can initial data in a matter action produce the wave?

**Yes, for a deliberately prepared source at leading order in the small cloud mass.** We give a family of solutions of one time-independent action on the static core. Changing the oscillator data changes the waveform. The construction accommodates a whole bounded class of conserved stresses, so agreement with a prescribed signal has little predictive power by itself. There is a substantial preparation cost. The [edge analysis](BOUNDARY.md) also exposes a stability problem with the original spherical support. We give a [modified support](TENSION.md) that restores a linear energy estimate.

## Scope

Use curvature radius one in the vacuum five-dimensional anti-de Sitter core. Multiply the matter action by a small positive $\delta$. Solve its equations on the unperturbed metric, then use $\delta$ times its stress in the first gravitational variation. In particular the entire material including its stored energy enters with weight $\delta$. Oscillator displacements need not be small in this convention. Choose a fixed preparation before taking $\delta$ small. We do not set a finite-amplitude range of validity.

Let $S$ be a smooth symmetric signed stress conserved on this metric, supported strictly inside a time cell of length $L$ and a spatial annulus away from the center and donor. The [switched wave](../../checkpoint_2026_12_15/incident/SOURCE.md) is an example for smooth vacuum data. We construct the coefficient $D+S$ where $D$ is a stationary spherical support present even when the signal is silent. The compact part has zero total Killing energy by conservation. No boundary source or external time function is used during the cell.

In static Cartesian coordinates $x^I=r n^I$ use
$$
 g_0=-N^2dT^2+\gamma_{0\,IJ}dx^Idx^J,\quad f=N^2=1+r^2,\quad \gamma_0={\bf1}-xx^t/f.
$$
Use the static orthonormal coframe given by $N$ and the positive square root of $\gamma_0$. Frame norms use the ordinary Euclidean norm of the entries. First take $D=\rho\,{\rm diag}(1,0,p,p,p)$ in a radial frame, $p=r^2/(3f)$, with a smooth radial density of compact support. The [modified edges](TENSION.md) change this only outside the active region. Choose a smooth nonnegative radial cutoff $0\le\eta\le1$, one on the allowed signal region and supported strictly inside the positive density region with unmodified $D$. Choose $\rho$ with smooth square root. Define
$$
 C=\rho/(8f),\quad E_*=\eta^2 C,\quad D'=D-E_* u^\flat u^\flat,\quad
 K=D'+C g_0,\quad V=-({\rm tr}_{g_0}D'+3C)/2,
$$
where $u=N^{-1}\partial_T$ at rest. Juxtaposition of covectors denotes tensor product.

## Five scalar fields and local oscillators

Let $X^0,X^I$ be scalar fields, $I=1,\ldots,4$. The four spatial gradients have positive definite Gram matrix $B_s$. Write $B^{AB}=g^{\mu\nu}\partial_\mu X^A\partial_\nu X^B$ for all five. In the constitutive functions above replace $x^I$ by $X^I$. Thus $g_0$ is a material tensor and the action is covariant on spacetime. These functions encode the core geometry and redshift in advance. They are independent of $X^0$ and of the desired waveform.

Choose an orthonormal basis $e^a$ of the fifteen symmetric matrices in the material coframe, with off-diagonal pairs weighted by $1/\sqrt2$. Use gain $g_c>0$ and let
$$
 Z=\eta g_c\sum_{a=1}^{15}e^a\sum_{n=1,3,5,\ldots}q_{an}/n,\qquad
 \omega_n=\frac{n\pi}{L N(X)}.
$$
Each spatial label also carries an uncoupled oscillator with frequency $\omega_1$. Put
$$
 \mathcal L_\sigma=-\tfrac12 K_{AB}B^{AB}-V-\tfrac12 Z_{AB}(B^{AB}-g_0^{AB}),
$$
$$
 I/\delta=\int\sqrt{-g}\,\mathcal L_\sigma\,d^5x+
 \int \sqrt{\det\gamma_0}\,d^4X\int ds\,
 \frac12\sum_j[(dq_j/ds)^2-\omega_j^2q_j^2] .
$$
Here $s$ is proper time along the curves of constant **spatial** labels. The time field $X^0$ is varied independently. The oscillator integral runs over an interior material region containing the support of $\eta$. In an open margin near its ends use zero histories, with zero readout coupling. Passive oscillators can be extended inside the cloud with data vanishing in this margin. No oscillator or line stress is used in the edge argument.

## Verification

1. Set $X=(T,x)$. Then $B=g_0^{-1}$. The interaction has zero value and zero force on the oscillators, while its metric derivative can be nonzero. Since $ds=N\,dT$, free oscillations have coordinate frequencies $n\pi/L$ everywhere. Choose the sine and cosine data by the [Fourier formula](COST.md) to obtain $Z=S$. Smooth compact data give rapid convergence with derivatives.
2. Let $E_s$ be the local energy density of the readout oscillators. Choose $\rho$ large enough for $E_s\le E_*/2$ and $\|S\|_{\rm F}\le C/2$ where $\eta=1$. These inequalities can hold uniformly for a family with uniform bounds on the stress supremum and on the time integral of its squared second derivative across all positions and family members. Put energy $E_*-E_s$ into the spare using amplitude $\sqrt{2(E_*-E_s)}/\omega_1$. The slack and cutoff make this smooth. Total oscillator energy remains spherical and constant. With no readout signal the spare alone suffices.
3. At identity $\mathcal L_\sigma=-C$ using dimension five. Metric variation gives $K+Z-Cg_0=D'+Z$. At fixed material curves and oscillator histories the line action varies by $-E_*\,\delta ds$ per reference volume. Since $\delta ds=-u^\mu u^\nu\delta g_{\mu\nu}\,ds/2$ and the reference spatial volume equals the actual rest volume, its stress is $E_* u^\flat u^\flat$. The sum is exactly $D+S$.
4. Diffeomorphism invariance gives the off-shell identity $\nabla^\mu T_{\mu\nu}=\sum_A\mathcal E_A^{\rm total}\partial_\nu X^A+\sum_j\mathcal E_j\partial_\nu q_j$ with variational derivatives per proper volume. Vary all fields along a compactly supported vector field and integrate by parts. The oscillators solve their equations, the stress is conserved and $dX$ is invertible. Thus all remaining equations hold. This step would fail for an unconserved target. [Direct equations](PRINCIPAL.md) include the acceleration of stationary lines and the characteristic speeds.
5. On the active patch $K$ has time entry $\rho-E_*-C$ and spatial eigenvalues at least $C$. Also $V=(\rho/f-E_*-3C)/2\ge 2C$. Hence $K+Z$ stays positive definite and $V-Z:g_0^{-1}/2\ge(2-\sqrt5/4)C$. A positive sigma kinetic matrix locally gives a sum of ordinary scalar kinetic stresses, each obeying the dominant energy condition by the squared-gradient inequality in any rest frame. Nonnegative potential and positive dust energy preserve it. Arbitrarily large off-target readouts need not have these signs.

## Implications

On the switched solution the prescribed angular metric is $qh$ in the [earlier notation](../../checkpoint_2026_12_15/incident/SOURCE.md), with zero angular field before the switch. Add the spherical gravitational response separately. With a vacuum gap and unchanged exterior parameters the donor rest mass changes by $-M_c/(4\sqrt{1+R_e^2+k_e^2})+O(M_c^2)$, where $M_c$ is the actual small cloud mass parameter and $R_e,k_e$ are the emission radius and proper radial velocity. Use the entire modified profile in $M_c$. Corrections to propagation of an order-$\delta$ angular signal from order-$\delta$ spherical changes are second order. We have not evolved the earlier spherical launch or solved the second-order energy exchange with the wave.

Reversing every readout oscillator's displacement **and** velocity changes $S$ to $-S$ at identical energy. Moving all energy to the spare gives no signal. With fixed marker and no other incoming wave those controls give twice the uncancelled linear expansion difference and the uncancelled difference respectively, if the original signal cancels it exactly. An equal mixture of signs removes the mean wave while retaining a nonzero mean square. No message from the receiver chooses the phases.

The cell has a specified initial slice. Oscillators repeat with sign reversed a time $L$ later. The construction gives no eternally quiet past. It requires detailed preparation, matter designed for this background and in the exact compact case countably many frequencies. Local characteristics and linear estimates do not prove nonlinear stability, global matching or a microscopic origin. [Checks](check_action.py) test the algebra and sign controls.
