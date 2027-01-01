# How much information returns through the particles?

**A fixed-order result.** In the [geometric experiment](../front/GEOMETRIC.md), count how many times the metric drives a change in the distribution that then sources the metric. The leading arrival coefficient at every count is determined by three numbers. They are a local velocity contrast, a pressure integral and the overlap of the two profiles farther out. After rescaling, the sequence is affine in the count. In particular a zero of the local contrast need not erase the second response.

The count separates terms in a linear integral equation. A detector receives their sum. It cannot switch off gravity along the way. We keep only first order in the amplitude of the initial disturbance throughout.

## Setup

Use [the axial system](../front/AXIAL.md), $\ell=2$, unit rest mass and $8\pi G=c_{\rm light}=1$. Assume the regularity and data of [the geometric proof](../front/GEOMETRIC.md) on a fixed finite optical path away from the center with a strict speed gap. Set $x=N^2$, $\kappa=r'/r$, $\nu=N'/N$. Prime is the outward optical derivative. Put launch at $z=0$, $d=t-z$, $L=c(-z)_+^p$ near the initial edge with $p\ge3$. Compare two static distributions of identical geometry and stress, second minus first. Define
$$
 W=xP_t,\quad g=x\Delta I,\quad
 J(z)=\int_0^z W(s)\,ds,\quad H(z)=\int_0^z W(s)g(s)\,ds .
$$
$P_t$ is one tangential pressure. Here $W,J,g$ denote scalar profiles. Write $\mathcal W$ for local particle energy, $j$ for squared angular momentum, $b$ for the distribution perturbation. With $v=p_r/\mathcal W$,
$$
 I=\int\frac{f\,p_\perp^4}{\mathcal W^3(1-v)^2}\,d^3p .
$$
Write $g_*=g(0)$, and subscript $o$ in vacuum where $g_o=0$. Define
$$
 \alpha=-cpr_*/2,\qquad D_m(d)=\frac{(p-1)!}{(p-1+m)!}d^{p-1+m}.
$$
Integration from zero delay takes $D_m$ to $D_{m+1}$.

Call the metric triple $(R,S,Z)$ of the axial system $M$. Let $M_0$ solve the three metric evolution equations with the prescribed initial data and $U=L_z=0$. Given $M_n$, solve transport with zero initial particle change to get $b_n$, hence $U_n,L_{z,n}$. Let $M_{n+1}$ solve the metric equations with these sources and **zero** initial data. Retain all purely metric terms. This specifies $M_{n+1}=T_f M_n$. The sum solves the coupled equations. Separate terms generally do not satisfy the constraint of the coupled problem.

## Coefficients

Beyond the short launch interval, at delay $0\le d\le\delta$, for each fixed $n\ge1$,
$$
 R_n=\alpha D_n A_n(z)+O(\delta^{p+n}),\qquad
 \Delta R_n=\frac{\alpha}{8}D_{n+1}B_n(z)+O(\delta^{p+n+1}).
$$
Set $A_0=1$. The result is
$$
 A_n=\frac{(-J)^n}{n!},\qquad
 \boxed{\displaystyle \sum_{n=1}^\infty s^{n-1}B_n
     =e^{-sJ}\big[g_*+g(z)-2sH(z)\big] .}                       \tag{1}
$$
This generates leading coefficients only. It makes no uniform estimate of remainders for large $n$. In vacuum with $J_o>0$ it gives
$$
 \frac{(n-1)!B_n(o)}{(-J_o)^{n-1}}=g_*+2(n-1)H_o/J_o .           \tag{2}
$$
Thus all second differences vanish. For $g_*=0$ and $H_o\ne0$, every term from the second onward has a nonzero leading coefficient and their signs alternate. [Two such zeros](EXTREMA.md) are forced under the conditions there.

## The two terms driving the recurrence

Let $\mathcal U$ be the shear projection, $D$ the static geodesic derivative. Keep $G_\pm$ and $C_1$ from [the geometric calculation](../front/GEOMETRIC.md), with $Y=X_{ab}P^aP^b$, $F_1=x f_E/(E r^2)$, $G_\pm=-Y[F_1/(1\mp v)+2f_j]/(2r)$,
$$
 C_1=\frac{-DG_+-(\kappa/2)(1+v)G_-}{1-v},\qquad
 K=\frac{vG_+-(1+v)G_-/2}{1-v}.
$$
The projections obey
$$
 \mathcal U(G_\pm)=rP_t,\quad
 \mathcal U(C_1)=-\kappa rP_t/2-r(xI)'/(8x),\quad
 \mathcal U(K)=r(I/4-P_t/2).                                    \tag{3}
$$
The first two are proved in the earlier calculation. For the third,
$K+G_+/2=-YvF_1/[2r(1-v)^2]$. Using $r^2vF_1=f_{p_r}/\mathcal W$, its projection is $-r/8$ times the integral of $p_\perp^4 f_{p_r}/(\mathcal W-p_r)^2$. Integration by parts gives $rI/4$ since the derivative of $(\mathcal W-p_r)^{-2}$ is $2/[\mathcal W^3(1-v)^2]$.

For any fixed index, exclude $t\le C_n^*\delta$ during the next local expansion. Enlarge the constants at each step so each short backward incoming, stationary and particle trajectory used here stays in the preceding region. Delay increases along those paths at rates $2,1,1-v$. Set $Q_n(d,z)=\int_0^d R_n(u,z)\,du$ in delay coordinates. Since $\partial_z|_d=\partial_t+\partial_z|_t$, the metric equations give
$$
 \partial_z|_d Q_n=\alpha D_{n+1}A_n'+O(\delta^{p+n+1}),\qquad
 S_n=\frac{\alpha}{2}D_{n+1}(A_n'-\kappa A_n)+O(\delta^{p+n+1}).       \tag{4}
$$
Indeed the common leading source is $-xU_{n-1}/r=-\alpha W A_{n-1}D_n+O(\delta^{p+n})$, absent for $n=0$. The $S_n,Z_n$ terms in the outgoing equation are a power smaller by their short integration paths. The incoming equation also has $-\kappa R_n$ and delay rate two. This proves (4) with $A_n'=-W A_{n-1}$ and $A_0'=0$ by integration, without differentiating a remainder.

Subtract $G_+Q_n$ from $b_n$. Its transport derivative cancels the source $(1-v)G_+R_n$. The residual contains $-(DG_+)Q_n-vG_+\partial_z|_d Q_n+(1+v)G_-S_n$. The remaining $Z_n$ term is odd in transverse momentum. Its shear projection gains an extra delay factor from angular transport [as in the earlier proof](../front/GEOMETRIC.md). Integrate in delay along a particle path, dividing by $1-v$. Smooth coefficients may be fixed at the endpoint to this order since the path length is $O(\delta)$ and $E,j,f_E,f_j$ are constant along it. Equation (4) gives
$$
 U_n=rP_t Q_n+\alpha D_{n+2}
       [A_n\mathcal U(C_1)-A_n'\mathcal U(K)]+O(\delta^{p+n+2}).       \tag{5}
$$
The mixed current of $G_+Q_n$ vanishes by transverse reversal, so $L_{z,n}=O(\delta^{p+n+1})$ there.

## Launch and induction

In the short launch region all paths, including the outgoing one, have length $O(\delta)$. There $M_n=O(\delta^{p-1+2n})$ by two integrations per iteration. Only $\Delta R_1$ needs a separate leading launch term. With $e=-z-t$ the direct transport of the two free initial pulses gives
$$
 b_0=\frac{\alpha}{p}\left[G_+d^p-G_-e_+^p+
 (G_--G_+)[d-(1-v)t]_+^p\right]+O(\delta^{p+1}).
$$
Only the last term has a shear difference at this order. The projection of $(G_--G_+)/(1-v)$ equals $-rI/4$ by radial reversal and identity (3) of [GEOMETRIC](../front/GEOMETRIC.md). Freezing at the launch radius after momentum integration costs one extra power as shown there. Integration through launch gives $B_1(0^+)=2g_*$. This boundary value refers to the expansion after launch. Equation (5) for $n=0$ gives $B_1'=g'$ so $B_1=g_*+g$.

For $n\ge1$ launch contributes $O(\delta^{p+1+2n})$ to $\Delta R_{n+1}$, at least one power beyond its leading term. Thus $B_{n+1}(0^+)=0$. After launch $\Delta S_{n+1},\Delta Z_{n+1}=O(\delta^{p+n+2})$ by the extra integration of the incoming and stationary equations, using (5), the current bound and the outgoing difference equation. Equivalently solve the three difference equations by bounded-coefficient characteristic iteration first for $\Delta R_{n+1}=O(\delta^{p+n+1})$, then improve the other two using their short paths. For $n=0$ the incoming and stationary launch terms of order $\delta^{p+1}$ can act on the outgoing ray only over length $O(\delta)$. Thus at leading contrast order only $-x\Delta U_n/r$ contributes. Substitution in (5) yields
$$
 B_{n+1}'=-W B_n+g'A_n+2g A_n' ,\qquad B_0=0 .
$$
The individual leading terms in (5) give $A_{n+1}'=-W A_n$ with $A_{n+1}(0^+)=0$. The inductions start with $R_0=\alpha D_0+O(\delta^p)$. Summing the recurrences formally and multiplying the second by $e^{sJ}$ gives (1).

## The measured combination and the feedback limit

In vacuum $r_o N_o^2\int_0^d\mathcal E\,du=(R+S+\nu_o Z/(2r_o))/2$ from the stationary metric equation and zero data at reception before arrival. For the cubic launch with $c=1$ define
$$
 F(d)=-\frac{64}{r_*x_*d^4}
       \Delta\left(R+S+\frac{\nu_o Z}{2r_o}\right).
$$
Write $F^{[n]}$ for the contribution from order $n$. Taking $\delta=d$ at reception gives
$$
 \lim_{d\downarrow0}\frac{F^{[n]}(d)}{d^{n-1}}
   =\frac{24 B_n(o)}{x_* (n+3)!},\qquad
 \boxed{\lim_{d\downarrow0}\frac{F-F^{[1]}}d
   =-\frac{g_*J_o+2H_o}{5x_*}.}                                  \tag{6}
$$
The second equality needs a tail estimate. A bounded metric produces a distribution of size at most $C\delta$ times its norm. On the finite strip bounded metric propagation gives $\|T_f\|\le C'\delta$. The Neumann series converges for sufficiently small delay. Its individual metric tails starting at order four are $O(\delta^{p+3})$. The order-three **contrast** also starts at $O(\delta^{p+3})$ by the fixed-order proof, leaving just the order-two term in the second limit.

The full-minus-first difference is a computational comparison. Higher powers in the first term itself also enter the total waveform at the same delays. [The numerical test](NUMERICS.md) isolates individual orders without fitting a high-degree polynomial to the total signal.
