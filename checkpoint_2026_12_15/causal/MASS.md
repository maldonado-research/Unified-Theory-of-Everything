# Does the launch have the right mass for a nearly stationary turn?

The [earlier local example](../reach/MARKER.md) and [original launch](../../checkpoint_2026_12_13/bath/TURN.md) have different round background masses. Adjusting one density lets us reproduce the short interval of opposite motion at **any** mass in the launch range, with the original total marker count. But a separate work bound obstructs a homogeneous route to that state even with some backwards field motion. This distinguishes matching a mass from matching a history.

## Fixing the round data

Use the same dimensionless units and potential as in the local example. Write $M$ for the five-dimensional Schwarzschild–AdS mass parameter, $x=a^{-2}$, $e=V+u^2/2+R$, $p=-V+u^2/2+R/3$, and
$$
 L=e-e^2-3(1+e)p=(1+e)(4V-u^2)-2e^2 .
$$
For a spherical, flux-free evolution after loading,
$$
 H^2+x=Mx^2+e(2+e),\qquad \dot H=L-x-2H^2 .                         \tag{1}
$$
In the nonuniform construction we impose the first relation on the uniform **initial** data only. The mass here identifies the spherical reference. No conserved global mass for a nonspherical vacuum is inferred.

Fix $\phi=.006$, $u=.001$. At $H=\dot H=0$ we need $x=L$ and $M=(L-e(2+e))/L^2$. The previous $R=.00037$ requires $9.50646<M<9.50648$. Instead take any $9.391\le M\le9.402$. Then
$$
 F(R)=L-ML^2-e(2+e)
$$
has opposite signs, positive then negative, at $.000504$ and $.000519$. Throughout this interval
$$
 F'=-(3u^2+4R)(1-2ML)-2(1+e)<-2.02.
$$
There is exactly one root in this interval and $4.4259<a<4.4261$ there.

To preserve the count put $n=(4.7/a)^3 m$ with $\langle m\rangle=1$. Use the one-pattern profile of [MARKER.md](../reach/MARKER.md), with $m=(1-\epsilon Q_2)^{3/4}/\langle(1-\epsilon Q_2)^{3/4}\rangle$ and $\epsilon=.01$. This rescales $B$ by $(4.7/a)^4$ relative to the mean-count-one normalization. The pole coefficient $C_p$ at the limiting root remains negative. Use the same $\kappa=6(1+e)u(-V')$ and mean cubic coefficient $A_3$ from that derivation, evaluated with the new density and count. Set $\sigma=-C_p/2$ fixed and
$$
 x=L-\kappa\delta,\qquad H_0=-\kappa\delta^2/2-(A_3-\sigma)\delta^3 .
$$
Substitute these expressions into (1)'s first relation, solving for $R(\delta)$. At zero the derivative in $R$ is $F'$, so the analytic implicit function theorem applies. The term $-\kappa t^2/2$ in the expansion rates uses the same varying $\kappa$ as in the initial data. Thus the leading square completion at $t=\delta+z\delta^{3/2}$ is unchanged. After division by $\delta^3$ the two total rates tend to $\sigma-\kappa(0)z^2/2$ and the pole adds $C_p$. The same limiting cap fraction follows. This uses the local, fixed conformal class in the earlier proof. [A nonquiet preparation](FILL.md) preserves the needed coefficients.

## A work bound with limited reversals

Consider an exactly homogeneous path on the post-shoulder branch, during contraction, with $M$ as above and $c=a/4.7$. Allow any internal energy exchange respecting $R\ge0$, (1), $\dot\phi=u$ and $\dot e=-H(3u^2+4R)$. Start at shoulder exit $\phi_s=.00123$, $4.69<a_s\le4.7$, with
$$
 W=c^4(e-V)+V-.01272,\qquad W_s<.000333.
$$
The original launch meets this last condition. With $I,I_x$ from [TURN.md](../../checkpoint_2026_12_13/bath/TURN.md), its cutoff-to-exit bound is
$$
 W_s\le e_s-.01272
 <.01303-.01272+.017(3I+2I_x+4\cdot.00022\cdot.044)<.000333 .
$$
Here $I=.000135+8(.028)(.00003)$ bounds the integral of $u^2$ and $I_x=.162^2(.0165)+.004^2(.044)$ bounds that of the squared store amplitude.

Suppose $\phi_s\le\phi\le.01023$ and $\int(-u)_+\,dt\le.0025$ since shoulder exit. Then **$a>4.49$ and $\dot H>.00024$ throughout contraction**. The path must turn within 73 proper units of exit if continued under these conditions. The earlier homogeneous proof gives stronger numbers for its specific oscillator histories. Here we can allow reversals and dispense with the post-shoulder kernel estimate.

To prove it work up to a first $W=.000344$ or $x=x_1=.0496$. Set $x_0=4.7^{-2}$, $V_-= .01272-.008(.00903)$ and $k=.000344+.01272-V_-$. Since $V\ge V_-$ and $c\le1$,
$$
 e\le E(x)=V_-+4.7^4x^2 k,\qquad H^2\le b(x)=9.402x^2-x+E(x)(2+E(x)).
$$
Both $b$ and $x+2b$ are convex. The endpoints give $b(x_1)<0$, $b(x_0)<.0173^2$ and $x+2b(x)<x_1$. This excludes the radial exit. Also $c^4|u|\le\sqrt{2k}<.029$, $|u|<.032$, $1-c^4<.167$ and $e<.01315$. Differentiating,
$$
 \dot W=-Hc^4u^2+(1-c^4)V' u .
$$
The second term can add work only on the backward segments. Total field variation is at most $.009+2(.0025)=.014$. Hence
$$
 W<.000333+.0173(.029)(.014)+.167(.008)(.0025)<.000344.
$$
This excludes the other exit. Finally (1) gives
$$
 \dot H>(1+.0126)(4V_--.032^2)-2(.01315)^2-x_1>.00024 .
$$
The bound on duration follows from $|H|<.0173$. This argument uses a homogeneous conserved mass throughout. Excluding a nonspherical approach would require controlling spatial forces, shear and the bulk response.

[Exact arithmetic and algebra](check_mass.py) verify the bounds and identities.
