# A stability test with the shear wave and particles coupled

In a **fixed cavity** the same five tensor patterns that [distinguish angular populations](CONTEXT.md) give a closed linear system with dynamical gravity. With matter between $4.67$ and $4.69$, enclosed mass parameter $7$ gives a positive conserved energy for every profile in the class below. Mass parameter $9$ gives growing solutions if the density tapers to zero at the outer edge. A wave can excite that growth even when the particle perturbation starts at zero.

This is a test of five left-invariant transverse traceless modes on the round three-sphere. We keep the radial particle displacements they drive. The two mass examples use the same radii as [the spherical calculation](../../checkpoint_2026_12_18/budget/STATIC.md). No moving donor, wall motion or incoming boundary signal is included.

## Five amplitudes and their sources

Set $\kappa_5^2=1$ and use the [static solution and particle Hamiltonian](STABILITY.md) with $M'=2r^3\rho/3$. Work on a finite interval $I=(r_-,r_+)$ with $0<r_-<a<b<r_+$, vacuum collars, regular $N,F>0$ on the closure, $M(a)=0$ and nonnegative continuous density supported on $[a,b]$. Assume $0<u=rN'/N<1$ throughout the closed layer. Use Dirichlet conditions on the wave at both ends.

Let $T_A$ be a fixed orthonormal basis of real symmetric trace-free $3\times3$ matrices in the unit left-invariant frame, with inner product $T:U=\operatorname{tr}(TU)$. Put $g_A=n^\top T_A n$. Allow any measurable family of even direction probabilities, constant in position on each three-sphere, with $\langle n_i n_j\rangle=\delta_{ij}/3$. Its matrix of fourth moments obeys

$$
 B_{AB}=\langle g_A g_B\rangle,\qquad
 0\le B\le I_5/3 .
$$

Indeed $(n^\top T n)^2\le n^\top T^2 n$ for every unit vector. Assume $B$ bounded below by a strictly positive multiple of $I_5$ on matter for the evolution below. The $P_4$ family in [the angular test](CONTEXT.md) has spectrum in $[34/315,6/35]$. The pointwise energy inequalities also apply to singular $B$, where only the measured combinations of particle motion are controlled.

Write the angular metric change as $2r^2\sum_A h_A T_A$, and radial displacement and canonical momentum changes as $\sum_A g_A q_A$ and $\sum_A g_A l_A$. Here $h,q,l$ are five-vectors. At unit rest mass use $E=\sqrt{1+Fp^2+j^2/r^2}$, $D=NF/E$, $K=(NE)_{rr}$, $C=Nj^2/(Er^2)$. Take particle derivatives at fixed momenta, then put $p=0$, $j=j_c(r)$. In particular

$$
 C=NEu,\qquad Lh:=(Ch)_r\big|_{p,j}=C(h'-d h),\qquad d=2(1-u)/r .
$$

The derivative uses $E_r/E=-u/r$ at the circle. The [orbit response](CONTEXT.md) gives $\dot q=Dl$, $\dot l=-Kq+Lh$. Its angular drift contributes zero to the linear stress for any of these direction laws. The mean direction change contracts an antisymmetric tensor with the isotropic second moment, and the change of the second moment is odd in $n$. Radial perturbations have zero scalar and vector moments by trace-freeness and reversal. The remaining mixed stress is trace-free and left-invariant, so lies in the same five modes. No independent changes of weights, angular momenta or initial directions are imposed.

Use the radial measure $d\mu=r^3 N\,dr/\sqrt F$ and set

$$
 W=\frac{\rho B}{NE},\qquad 2G=\rho(2u I_5/3-u^2 B)\ge0 .
$$

Coefficients involving particles are used only where $\rho>0$. With $\tau$ the mixed angular stress amplitudes, superposition of the single-particle test in [the angular calculation](CONTEXT.md) gives, for every wave test $v$,

$$
 \int v^\top\tau\,d\mu=\int\left[-2v^\top G h+(Lv)^\top Wq\right]d\mu .
$$

The [tensor equation](../../checkpoint_2026_12_18/medium/SOURCES.md) has $k=8$ here. Multiply it by $r^3v\,dx$ with $dx=dr/(N\sqrt F)$, and integrate by parts. The closed equations become

$$
 \int\left[\frac{v^\top\ddot h}{N^2}+Fv'^\top h'
 +v^\top(8 I_5/r^2+2G)h-(Lv)^\top Wq\right]d\mu=0,
 \qquad \ddot q/D+Kq=Lh .
$$

Testing with $\dot h$ and $W\dot q$ gives a conserved energy $\mathcal E$,

$$
 2\mathcal E=\int\left[\frac{|\dot h|^2}{N^2}
 +\frac{\dot q^\top W\dot q}{D}\right]d\mu+\mathfrak a[h,q],
$$
$$
 \mathfrak a[h,q]=\int\left[
 F|h'|^2+8|h|^2/r^2+2h^\top Gh
 +Kq^\top Wq-2q^\top W Lh\right]d\mu .
$$

The omitted endpoint power $[r^3N\sqrt F\, h'^\top\dot h]$ vanishes. The weak form keeps the derivative on the wave test, allowing radial variations of the direction law.

## Why a steep density need not destroy positivity

Define
$$
 S=1-3M/r^2-M^2/r^6,\qquad X=M'/r^3=2\rho/3.
$$
Suppose $S>0$ on the closed layer. The [test-particle frequency](STABILITY.md) gives
$$
 DK=\frac{N^2}{F}\left[4S+(1+2r^2)X\right]>0 .
$$
At one radius resolve $h,h',q$ in the same orthonormal eigenbasis of $B$. This is a pointwise calculation on **already differentiated** vectors. No derivative of that basis occurs. In a component with eigenvalue $c$ write $w=\rho c/(NE)$. Completing the oscillator square $wK(q-Lh/K)^2$ subtracts $A(h'-dh)^2$, where

$$
 \frac{A}{F}=\frac{w C^2}{KF}
 =\frac{\rho c F u^2}{4S+(1+2r^2)X}
 \le\frac{3c u^2}{2(1+u)} .
$$

Here $F(1+u)=1+2r^2$. The enclosed mass derivative term in the orbit frequency controls this subtraction even for a narrow layer. Weighted Cauchy–Schwarz, $F(1-u)=1-2M/r^2\le1$, and $0<u<1$ imply
$$
 A(h'-dh)^2\le \theta(Fh'^2+8h^2/r^2),\qquad
 \theta=\frac{A}{F}\left(1+\frac{Fr^2d^2}{8}\right)
 \le\frac{3c u^2(3-u)}{4(1+u)}
 \le\frac{3c}{4}\le\frac14 .
$$
The penultimate step follows from $1+u-u^2(3-u)=(1-u)(1+2u-u^2)$. In the $P_4$ family $\theta\le9/70$.

Equivalently the absolute cross term $2|w q Lh|$ is bounded by $\sqrt{\theta}$ times $Fh'^2+8h^2/r^2+wKq^2$. Summing, the full potential controls **at least one half** the uncoupled positive potential, or $1-3/\sqrt{70}$ in the $P_4$ family. Energy conservation therefore bounds the wave and the weighted radial oscillators uniformly in time. Angular changes invisible to the stress can accumulate.

## When a wave can excite an instability

Take the Hilbert norm
$$
 \|(h,q)\|_{\mathcal H}^2=\int\left(|h|^2/N^2+q^\top Wq/D\right)d\mu .
$$
The wave space is weighted $L^2$ on $I$. The oscillator space is weighted $L^2$ on matter alone, with equality modulo null sets. The form domain is $H_0^1(I;\mathbb R^5)$ for the wave and the entire oscillator space for $q$. Even without $S>0$, $DK$ is bounded on the layer. Young's inequality bounds the integrated absolute cross term by $\epsilon\int F|h'|^2d\mu+C_\epsilon\|(h,q)\|_{\mathcal H}^2$ for every $\epsilon>0$. Thus adding a sufficiently large multiple of the Hilbert norm squared makes the form norm equivalent to the complete domain norm. The closed, densely defined, lower-bounded symmetric form defines a self-adjoint operator $\mathcal A$. The spectral theorem gives the finite-energy evolution $\ddot z+\mathcal A z=0$, $z=(h,q)$, conserving the displayed energy by spectral truncation.

Suppose $S(b)<0$, $\rho(b)=0$ and matter occurs arbitrarily close to $b$. By continuity $K<0$ on a neighborhood of $b$. A nonzero smooth $q$ supported in a positive-density interval there gives $\mathfrak a[0,q]<0$. Therefore for some $\delta>0$ the spectral projection $\Pi$ onto $(-\infty,-\delta]$ is nonzero. This argument works for continuous spectrum too.

**The entire negative band cannot be hidden from the wave.** Otherwise the range of $\Pi$ would lie in the oscillator space. The band is bounded by semiboundedness, so every vector $(0,q)$ in the range lies in the operator domain and $\mathcal A(0,q)$ remains in that space. Testing against every $(v,0)$ gives $\int(Lv)^\top Wq\,d\mu=0$. Extend $f_0=(r^3N/\sqrt F)CWq$ by zero in both vacuum collars. It is integrable by the weighted norm. Distributionally $f_0'+d f_0=0$, using any continuous extension of $d$ through the collars. An integrating factor and compact support force $f_0=0$. Positivity on matter implies $q=0$, a contradiction.

Consequently some smooth compact wave datum $z_0=(v,0)$ has $\Pi z_0\ne0$ by orthogonality and density. Start with this displacement and zero velocities. With $m=\|\Pi z_0\|_{\mathcal H}^2$ the wave pairing satisfies
$$
 \langle z_0,z(t)\rangle_{\mathcal H}\ge m\cosh(t\sqrt{\delta})-\|z_0\|_{\mathcal H}^2.
$$
Indeed the nonnegative spectrum contributes cosines and the negative spectrum contributes hyperbolic cosines. The same initial vector used as **velocity**, with zero displacement, gives a lower bound $m\sinh(t\sqrt\delta)/\sqrt\delta-t\|z_0\|_{\mathcal H}^2$ for $t\ge0$. Thus even an initially unchanged metric with a wave velocity and undisturbed particles can lead to exponential growth of the wave norm. The proof supplies no discrete eigenmode, exterior-only launch or observed growth rate.

## Two mass checks

On $[4.67,4.69]$ both $M(b)=7$ and $9$ obey $2M<r^2$. At fixed mass $S$ increases with radius and at fixed radius it decreases with mass. Thus $S(4.67,7)>0$ suffices for the first example and $S(4.69,9)<0$ gives the outer instability for the second. The tests leave intermediate profiles open. The sign of the instantaneous local contribution after rescaling the wave can differ between populations even in the stable case. The conserved energy uses the original wave and the moving particles together.

[Exact checks](check_energy.py) cover the force derivative, power balance, five-component bound, sign identities and the two mass examples. The spectral argument above is analytic. It applies to this static linear problem for the specified initial particle data, without establishing nonlinear stability or stability in the scalar sector.
