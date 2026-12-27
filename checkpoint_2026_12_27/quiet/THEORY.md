# Two angular degrees and a quiet cloud

**Conditional result.** In the dilute linear model below, two exact transmitted histories, of angular degrees 20 and 48, determine the radial distribution of stiff material. They can be arbitrarily short open intervals starting at the first arrival. Each history must be a calibrated signed difference from a soft control. Only the response linear in both cloud mass and wave amplitude enters. The proof uses derivatives of unbounded order. It gives no finite sampling rule or practical precision guarantee.

In the [earlier initial-value problem](../../checkpoint_2026_12_19/compression/INVERSE.md), the wave was already in the material at the initial time. The portion of the cloud contributing to the signal grew with receiver time. For a wave entering an initially quiet cloud, every layer first transmits on **the same outgoing characteristic**. Time of first arrival alone cannot separate depths. We use the higher derivatives of the response and its angular dependence.

## Setup and data

Use [the independent fluid layers](../../checkpoint_2026_12_19/compression/SIGNAL.md) on a compact annulus strictly inside $0<x<\pi/2$. Set
$$
 r=\tan x,\quad f=1+r^2,\quad w=r^2/(3f),\quad a=1+w,\quad
 k=\ell(\ell+2),\quad m=k-3,\quad A=(k-6)/3,\quad h=3f/(2r)-r .
$$
The total mass distribution is $dM=2r^3 f\rho\,dx/3$. Within each layer an unknown fraction $\alpha(x)$ has pressure slope $\sigma_1=1$, the remainder $\sigma_0=0$. The comparison run has $\sigma_0$ everywhere. All layers and their perturbations are at equilibrium and quiet ahead of the wave. At this order the mass fractions contribute independently, with the same incident wave in both runs. We infer $\alpha\,dM$, hence $\alpha$ almost everywhere with respect to the mass if $dM$ is known. There is no claim of identifying an arbitrary material equation of state.

Write $u=T-x$, $v=T+x$. In each experiment a known outgoing master wave $\Phi$ first arrives on $u=u_0$. With $\tau=u-u_0$ its expansion is smooth from the right to every order at $\tau=0$, starting with $b_n\tau^n/n!$, $b_n\ne0$, $n\ge4$. A polynomial pulse proportional to $[4z(1-z)]^5$ for $0\le z=\tau/d\le1$ has this property with $n=5$. Prescribe it on an initial null line $v=v_b$ crossing the front in vacuum inside the cloud's inner radius. Give zero data on $u=u_0$. The leading coefficient stays constant along the front by the homogeneous wave equation. Assume no independent incoming waves or early returns from boundaries. The observed difference field $\phi$ is given on $v=v_c$ beyond the whole cloud. The same argument applies at a fixed exterior radius. We only need the segment before any unrelated signal can return. The [moving dust and receiver](../../checkpoint_2026_12_19/compression/RESPONSE.md) require the additional calibrated causal inversion described below.

## A frequency calculation confined to the direct signal

Place the time origin before the first nonzero data on the strip by a common shift. Use a real Laplace parameter $s$ sufficiently large and put $q=s^2$. We can calculate the front coefficients using a smooth extension of
$$
 V=(k+3/4)f/r^2-f/4
$$
with compact support on the full line that agrees on a slightly larger strip than the experiment. This construction avoids imposing conditions at the center or the anti-de Sitter boundary. Choose a fixed source point between the launch and cloud, closer to the launch than to the first layer if necessary. Supply the trace of the prescribed common solution there and continue it in time with a cutoff. Use the decaying right solution of the transformed homogeneous equation beyond that point. Equivalently use the retarded half-line solution with this Dirichlet trace. The **difference** obeys a retarded full-line problem with sources only in the cloud. Finite propagation and uniqueness give the original fields up to any sufficiently small positive $\tau$. A reflection from the source point costs at least twice the gap to the cloud. Extensions to later times affect no front coefficient. This argument assumes the annulus is strictly separated from both launch and observation.

Let $Y_+,Y_-$ solve $Y''=(q+V)Y$, decaying at the right and left ends respectively. Primes denote $\partial_x$ and $p=Y_+'/Y_+$, $n_-=Y_-'/Y_-$. Their leading terms are $-s,+s$. For an observer at $x_c>x$, the Green kernel for $-\partial_x^2+q+V$ is
$$
 G_s(x_c,x)=\frac{Y_+(x_c)}{Y_+(x)}\frac1{n_--p}.
$$
Its logarithmic derivative in the source coordinate is $n_-$ by constancy of the Wronskian. The incident solution is proportional to $Y_+$. For the transformed $D_x+E$ source, integration by parts therefore pairs the Green kernel with $E-n_-D$. This includes the displacement of the layer density. Omitting the derivative changes the result. Use compactly supported smooth density, or interpret that derivative weakly.

Here are the algebraic steps, with hats for Laplace transforms. For $i=0,1$ let
$$
 B_i=fa(r-3f\sigma_i/r),\quad c_i=3B_i/r-kf\sigma_i/r^2,\quad
 d_i=(q-A)(q-c_i)-2mB_i/r .
$$
The quiet-data equations of one layer reduce to
$$
 \begin{pmatrix}q-A&B_i\\2m/r&q-c_i\end{pmatrix}
 \binom{\widehat\zeta_i}{\widehat Z_i}
 = \frac{kf\widehat\Phi}{3r^{3/2}}\binom{h+p}{m/r^2}.
$$
In particular the spatial derivative in the first forcing is retained, including the derivative of the front. Let $X=\Delta\widehat\zeta$, $L=X+3rfa(\Delta\widehat Z+3X/r)/k$. The difference equations give
$$
 (3q+k)L=2mX,\quad
 X=\frac{3f^2a}{r}(\sigma_1-\sigma_0)\frac{q+k/3}{d_1}\widehat Z_0 .
$$
The [conserved source](../../checkpoint_2026_12_19/compression/EINSTEIN.md) gives
$$
 \widehat E-n_-\widehat D=
 \frac{2r^{3/2}\rho\alpha}{m}
 \left[(h+n_-)L+\frac{m}{3r}(L-X)\right].
$$
Substitution cancels the $q+k/3$ factor. For the specified unit contrast $\sigma_1-\sigma_0=1$, put $S=A+2rh$. The transmission formula on the extended problem is
$$
 \widehat\phi(x_c)= -km\,\widehat\Phi(x_c)\int
 \frac{(q-S-2rp)(q-S-2rn_-)}{(n_--p)d_0 d_1}\,d\nu,
 \qquad d\nu=\frac{f^2a}{r^7}\alpha\,dM . \tag{1}
$$
The formula follows by multiplication, so it does not require dividing by observed wave values.

## Which coefficients can be read?

Write $g=2s/(n_--p)$. It equals a constant times $Y_+Y_-$, so $g'=(p+n_-)g$ and $g''=2(q+V+p n_-)g$. Define $C_{2j}$ by the expansion
$$
 \sum_{j\ge0}C_{2j}q^{-j}\ \sim\
 \frac{q^2}{d_0d_1}\left[
 ((q-S)^2-4r^2(q+V))g-2r(q-S)g'+2r^2g''\right]. \tag{2}
$$
Use the series as a formal expansion to each finite order, without assuming convergence. Indeed the left and right logarithmic derivatives follow from $L'+L^2=q+V$. Insert $L=\pm s+\sum_{j\ge1}a_js^{-j}$, solve recursively, and interchange the signs by $s\mapsto-s$. To bound the remainder on the compact strip, integrate the error in the direction from the decaying end. The error satisfies a linear equation with damping the sum of the magnitudes of the exact and approximate logarithmic derivatives and forcing equal up to sign to the residual. For large real $s$, $q+V>0$ and positivity and convexity preserve the signs starting from the free ends. Damping is at least $s/2$ on the support and the error starts at zero. The sup error is at most $2/s$ times the residual bound. Derivatives follow from the Riccati equation by taking extra orders. Thus $g$ starts at one and has only even inverse powers to all orders, uniformly on the cloud. The symmetric product in (1) eliminates the apparent relative $1/s$ correction.

The first two terms for slopes zero and one are
$$
 C_0=1,\qquad
 C_2=-\frac{79r^2+95}{8}-\left(\frac{75}{8}+\frac{3k}{2}\right)\frac{f}{r^2}.
$$
Set $h_j(\ell)=\int C_{2j}\,d\nu$. In front coefficients, (1) gives
$$
 \phi\ \sim\ -\frac{km}{2}\sum_{j\ge0} h_j(\ell)\,I^{5+2j}\Phi ,
 \qquad I F(\tau,x)=\int_0^\tau F(z,x)\,dz . \tag{3}
$$
Here the integral is **at fixed $x$**, then evaluated at $x=(v_c-u)/2$ for the collar. Integrating along the moving observation line would generally change the coefficients.

To justify (3), the common wave is smooth up to the front from its illuminated side by the characteristic integral equation. At fixed radius the layer variables follow by time integration with smooth coefficients. For the outgoing difference beyond the cloud the retarded tail integrates each such source over $0\le z\le\tau$ at every radius. In the [Riemann kernel representation](../../checkpoint_2026_12_19/compression/INVERSE.md) the derivative source also gives a front term at $z=\tau$ and derivatives of the smooth kernel. The region is compact and strictly separated from the observation line. Thus these expressions have one-sided derivatives of every order, uniform in a neighborhood of the observation point, even for bounded measurable fractions. At fixed $x$ the Laplace transform of a retarded smooth front, after removal of the arrival exponential, has coefficients $F^{(j)}(0+)s^{-j-1}$ by repeated integration by parts with a local cutoff. Equality of transformed expansions proves equality of every Taylor coefficient. Smoothness then allows substitution of the moving $x$. No inverse Laplace estimate from approximate data is used.

For nonzero stiff mass the transmitted difference starts at order $n+5$, with factorial coefficient $-km b_n h_0/2$. Divide by the known factor to infer $h_0$. Subtract that full term of (3) using the known common solution. The next term starts exactly two orders later if $h_1\ne0$. Continuing by induction determines each $h_j$ including any zeros. Two different $k$ values already separate the $r^2$ and $r^{-2}$ moments after $h_0$ is known. If using equal-clock expansion instead of the collar, assume the regular direct window and known initial geometry of the [receiver map](../../checkpoint_2026_12_19/compression/RESPONSE.md) separately for each degree. Its Volterra kernel has nonzero diagonal $-2km/(9a_{\rm wall}^{7/2})$ in the stated convention. With a smooth kernel and monotone regular clock, one differentiation reduces inversion to a second-kind equation. Uniqueness follows by Grönwall's inequality. This adds one order to the onset.

## Why two degrees suffice for every order

The order $q^{-j}$ coefficient in (2) is a Laurent polynomial in $r^2$ with powers from $-j$ through $j$. Its top coefficient $U_j$ is independent of $\ell$. Its bottom coefficient is denoted by $D_j(N)$, $N=\ell+1$. We show
$$
 U_j\ne0,\qquad D_j(21)\ne D_j(49)\qquad (j\ge1). \tag{4}
$$
Consequently at each order $j$ the two measurements give an invertible two by two system for the new moments $\int r^{2j}\,d\nu$ and $\int r^{-2j}\,d\nu$ after subtraction of the known lower orders. The positive powers alone, together with the total, determine a finite measure uniquely because polynomials are dense in continuous functions on the compact interval of $r^2$. The map $x\mapsto r^2$ there is one-to-one. This proves the stated result.

### Extreme powers of the Green function

Write $g\sim\sum_{j\ge0}g_j q^{-j}$. Eliminating $p,n_-$ gives
$$
 g^2=1+q^{-1}\left(\frac{gg''}{2}-\frac{(g')^2}{4}-Vg^2\right),
 \qquad g'''=4(q+V)g'+2V'g . \tag{5}
$$
Use $g_0=1$. Each $\partial_x=f\partial_r$ changes a monomial degree by $+1$ or $-1$. Also $V$ has only powers $-2,0,2$ of $r$. The first identity proves the Laurent range $[-j,j]$ in $r^2$ for $g_j$ inductively. The same bound follows for $C_{2j}$ by (2), since $S$ is affine in $r^2$ and
$$
 d_i/q^2=1-(A+c_i)/q+(Ac_i-2mB_i/r)/q^2
$$
has both displayed correction coefficients in the range $[-1,1]$.

From the second identity of (5), the top coefficients of $g_j$ are $G_j(0)$ and the bottom ones $G_j(N)$, where
$$
 G_0(z)=1,\qquad
 G_j(z)=\frac{(2j-1)((2j-1)^2-4z^2)}{8j}G_{j-1}(z).
$$
Indeed $4g_j'=g_{j-1}'''-4Vg_{j-1}'-2V'g_{j-1}$. At the top retain $r^2\partial_r$ and $-r^2/4$ for derivative and potential, respectively. At the bottom retain $\partial_r$ and $(N^2-1/4)r^{-2}$. Matching the extreme derivative powers gives the two recurrences. This extracts polynomial coefficients and does not extend the physical cloud to either endpoint.

### Top coefficient

At the top, $S$ contributes $r^2$, and the top terms of $c_0,c_1$ are $4r^2,-8r^2$. The product $d_0d_1/q^4$ thus contributes $1+4t-32t^2$ to the extreme series, $t=r^2/q$. In the numerator of (2), after division of the bracket by $q^2$, the $1/q$ term acting on $g_{j-1}$ contributes $-(4j+2)G_{j-1}(0)$, including $-2r g'_{j-1}$. The $1/q^2$ term acting on $g_{j-2}$ contributes $2(2j-3)^2G_{j-2}(0)$. Hence with zero negative indices and $U_0=1$,
$$
 U_j=G_j(0)-(4j+2)G_{j-1}(0)+2(2j-3)^2G_{j-2}(0)-4U_{j-1}+32U_{j-2}.
$$
Multiplication by $8^j j!$ sends $G_j(0)$ to an odd integer. All other terms after scaling are even integers by induction. Thus the top coefficient never vanishes.

### Bottom coefficient

At the bottom all numerator corrections beyond $g$ drop out since factors $r\partial_x$ or $r^2\partial_x^2$ cannot reduce the exponent further, and $r^2V$ has no negative powers. Only $c_1$ contributes a bottom correction to the denominator, giving
$$
 D_0(N)=1,\qquad D_j(N)=G_j(N)-(N^2+8)D_{j-1}(N).
$$
The [exact rational check](check_theory.py) verifies $D_j(21)\ne D_j(49)$ through $j=128$. For both $N$ it also verifies $0<D_{128}(N)/G_{128}(N)<1$. This finite check is part of the proof.

For $j\ge129$, put $R_j(N)=G_j(N)/G_{j-1}(N)$. Directly,
$$
 0<\frac{N^2+8}{R_j(N)}\le\frac{49^2+8}{R_j(49)}
 <\frac{3000}{j^2}<1 .
$$
Consequently $1-3000/j^2<D_j(N)/G_j(N)<1$ by the recurrence. Telescoping the odd factors gives
$$
 \left|\frac{G_j(49)}{G_j(21)}\right|
 =\prod_{n=21}^{48}\frac{2j+2n+1}{2j-2n-1}
 \ \ge\ \frac{2j+43}{2j-43}.
$$
The last factor times $1-3000/j^2$ exceeds one. Both polynomial inequalities after clearing denominators have positive coefficients in $j-129$, as the script checks. Thus $|D_j(49)|>|D_j(21)|$ on the entire tail, proving (4).

## Why this is a uniqueness test only

This result requires two entire exact histories and a known response operator, not two readings. The early response vanishes to high order. A bounded error in the measured function does not bound its high derivatives. In fact, for an ordinary integrable positive mass density one can perturb a half-stiff mixture by $\pm\sin(nx)/2$ and keep both profiles feasible. Their distance in mass-weighted mean absolute value stays positive in the limit. Their transmitted differences approach zero uniformly on a closed short direct window because the kernels are continuous there in time with values in $L^1(dM)$, and oscillatory integrals tend to zero uniformly on a compact family by a finite-net argument. This also holds after a bounded receiver map. These two smooth histories therefore do not yield a stable reconstruction over unrestricted spatial profiles.

Changing the preparation, allowing unknown independent incoming radiation, fitting a single unpaired total signal or allowing arbitrary sources changes the inverse problem. There is no inference of a stable finite-mass material or a detectable effect. [Research context and primary sources](LITERATURE.md).
