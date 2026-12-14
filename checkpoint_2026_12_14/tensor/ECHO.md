# The first echo arrives while the shell is still expanding

**Claim.** For the explicit finite spectrum of the [oscillator study](../../checkpoint_2026_12_13/bath/TURN.md), the expansion following the guaranteed minimum persists for at least 5.5 proper time units. The first recurrence of the initial drive is centered at conformal lag 6. The finite kernel has earlier tails. The proof also bounds the impulse due to that return on the actual trajectory. It covers every $N\ge16384$ and every incident angle of that study. The upper limit on time is a proof window. Subsequent behavior remains open.

Use the same instantaneous guarded volume law, post-cutoff isolation and initially quiet reservoir. Reuse the [equations and bounds](../../checkpoint_2026_12_13/bath/TURN.md) through the first minimum. In particular $t_b<4.824$, $4.542<a_b\le4.7$, $A_b=e_b-V_b^{\rm turn}<0.00051$, $e_b<0.016$ and $q_b=\phi_*-\phi_b>3.17$. The scalar is moving forward on the quadratic branch and $\phi_b<0.00123+0.009=0.01023$. Here $V_b^{\rm turn}=V(\phi_b)$. Time $\eta$ is conformal from cutoff, with $c=a/4.7$ and $d\eta=dt/c$. Write $s=t-t_b$ for elapsed wall proper time since the turn. The subscript $b$ indicates that turn.

## The response through the first return

The kernel is $\sum_{n=0}^{N-1}\lambda_n^2\cos(\Omega_n z)$, with
$$
\Omega_n=(n+\tfrac12)2\pi/6,\qquad
\lambda_n^2=\frac{4\cdot100^2}{6(\Omega_n^2+100^2)} .
$$
For $0\le z\le10.69$ one has
$$
K_N(z)=K_0(z)-K_6(z)+B(z),\quad
K_j(z)=100\exp(-100|z-j|),\qquad \int_0^{10.69}|B(z)|\,dz<0.0025. \tag{1}
$$
Indeed, the full series is the alternating train of images spaced by 6. After keeping the central and first positive-lag images, the other images contribute at most $4(10.69)100/2^{131}$ by geometric summation. The omitted high-frequency tail is bounded by
$$
\min\{0.372,\ 0.0000227/|\sin(\pi z/6)|\}
$$
by the same absolute and partial-sum estimates as in the first-turn proof. Split at 3, 6 and 9. Each of the first three pieces has length 3 and a sine zero at one endpoint. Use 0.372 for distance below 0.0001 and then use the distance divided by 3 as a lower bound on the absolute sine. The last piece stops 1.31 short of the next zero. Since $\log(30000)<10.5$ and $\log(3/1.31)<1$, the total tail costs at most
$$
3(0.372)(0.0001)+3(0.0000227)(3(10.5)+1).
$$

Take $0\le s\le5.5$ provisionally with $H\ge0$, $q>3.13$ and $0<u=\dot\phi<0.04$. Since $\dot e=-H(3u^2+4R)$ and $\dot H\le G=a^{-2}-2\mu a^{-4}\le1/(8\mu)<0.01332$,
$$
e<0.016,\quad 0.966<c\le\exp(0.01332s^2/2)<1.224,\quad
\eta<10.69,\qquad \eta-\eta_b<5.7 .
$$
On this radius range $a^2<4\mu$, hence $G>0.004289$ by the lower endpoint at $a=4.542$ and upper mass 9.402.

Put $f=gcu$, with $g=\sqrt{\gamma(\phi)}=\sqrt8$ after the shoulder. Throughout the past and current interval $0\le f\le0.162$, using the inherited bounds up to the minimum. Along this trajectory let $Z=K_0*f$, $Z_N=K_N*f$ and $\delta=Z_N-Z$, with convolutions from cutoff. Then
$$
\delta=-K_6*f+B*f\le0.0025(0.162) .
$$
The one-sided inequality is important. The echo can be large but helps drive the field forward. With $P=c^3u$ and $F_s=0.0025q$,
$$
P'=c^4F_s-g(Z+\delta),\qquad Z'=100(gP/c^2-Z)
$$
in conformal time. The inherited cone $0\le Z\le22P$ persists. At the upper face
$$
Z'-22P'\le[100(g/0.966^2-22)+g\,22^2]P-22(c^4F_s-g\delta)<0 .
$$
The lower face has $Z'\ge0$ and at the vertex $P'>0$. This excludes a first stall.

## Cumulative displacement and pressure

No absolute smallness of the returned force is needed. Since $K_6$ has full-line mass 2, the part of its convolution from drive before the minimum contributes at most $2\int_0^{\eta_b} f\,d\eta\le2\sqrt8(0.01023)$ to the integral over $[\eta_b,\eta]$. For drive after the minimum the lag stays below 5.7. The kernel mass there is below $\exp(-30)$, so the additional integral is below $0.162(5.7)2^{-30}<10^{-8}$.

Now $L_*=P-gZ/100>0.32u$ and $L_{*,b}\le u_b<0.032$. In proper time $\dot L_*=c^3 F_s-g\delta/c-8u$. With $F_s<0.008$ the displacement $D(s)=\phi-\phi_b$ satisfies
$$
8D(s)\le0.032+0.008(1.224)^3s+16(0.01023)
+\sqrt8\left[10^{-8}+0.0025(0.162)s/0.966\right].
$$
In particular $D(s)<0.0245+0.002s\le0.0355$. This keeps $q>3.13$. Also $A=e-V\le A_b+0.008D(s)$, so $u\le\sqrt{2A}<0.04$.

For $s\le1$, $\dot A\le0.008u$ implies $\sqrt{2A}\le0.032+0.008s$ by integration. Thus $\dot H\ge0.004289-3(1.016)(0.032+0.008s)^2$, which exceeds 0.00033 through $s=0.48$. Integrating the polynomial gives $H(s)/s>0.00027$ for $0<s\le1$. For $1\le s\le5.5$, use $3u^2+4R=4A+u^2$ and $\int_0^s u^2\,dt\le0.04D(s)$ with time measured from the minimum. Then
$$
\frac{H(s)}s\ge0.004289-1.016\left[4(0.00051)+(0.032+0.04/s)(0.0245+0.002s)\right]>0.00027 .
$$
The product is convex in $s$, so the two endpoints suffice. These inequalities preclude a first exit and justify the provisional bounds.

## An impulse test

In contraction $\dot H\le G<0.0069$ and $H(0)<-0.0134$, so $\eta_b\ge t_b>0.0134/0.0069$. Also $\eta_b<4.824/0.966<5.9$. At $s=5.5$, $\eta\ge\eta_b+5.5/1.224>6.43$. Thus the entire first return window $[5.9,6.2]$ is inside the proved expansion interval. By $\eta=0.046$ the shoulder has ended and $\int_0^{0.046} f\,d\eta\ge0.00123$ because $g\ge1$. For each such early input time the shifted echo center lies at least 0.1 from either end of the return window. Its integrated weight there exceeds $2(1-2^{-10})$. Other drive contributions to the echo have the same sign. Using (1) gives
$$
\int_{5.9}^{6.2}(Z-Z_N)\,d\eta
>2(1-2^{-10})(0.00123)-0.3(0.0025)(0.162)>0.00233 .
$$
This compares the response functions on the **same moving history**. The contribution to comoving momentum has an additional factor of $\sqrt8$. A [separate work estimate](RETURN_WORK.md) proves negative power during part of the window. The impulse alone does not compare displacements of two different solutions. [Rational checks](check_return.py) accompany these estimates. See [ENERGY.md](ENERGY.md) for the tensor estimate over the same times.
