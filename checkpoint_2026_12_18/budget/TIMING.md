# How much does the supporting mass move the first ray?

A positive spherical cloud delays an outgoing front that starts at the old radius. To keep the [same receiver time](../synchronization/PREDICTION.md), **the required starting radius moves outward** throughout the benchmark window. This conclusion survives retuning the mass of the falling dust. Its change in clock rate partially cancels the extra optical time. The required local width can increase or decrease.

The result concerns the characteristics of the spherical geometry. The amplitude of an angular wave, its scattering in matter and the expansion of the receiver require additional calculations. A small spherical mass of the same order as the wave amplitude first affects that angular response at mixed second order. A large mass scan tests the timing model alone.

## Which clocks are held fixed?

Use the [exterior clock and tortoise coordinate](../../checkpoint_2026_12_14/tensor/PATHS.md) $T_o,X_\mu$, with $X_\mu'=1/f_\mu$, $X_\mu(\infty)=0$ and $f_j(r)=1+r^2-j/r^2$. Keep the mass in the vacuum gap $\mu=9.39599058433817$ and its outer wall trajectory fixed. The last emission on the donor has the same $R_e=4.695130200337535$, inward proper speed $k_e=0.4891146167836832$ and $T_e=-0.0001934690349607$. Exterior time vanishes when this last direct ray arrives at the wall.

Here **interior** static time $T_i$ and donor proper time $\tau$ vanish at that emission, as in the [initial data construction](../../checkpoint_2026_12_15/incident/SOURCE.md). Wall proper time $t$ is measured from activation. Define
$$
 u(t)=T_o(t)-X_\mu(a(t))-[T_e-X_\mu(R_e)],\qquad
 \dot u=\frac{1}{\sqrt{f_\mu(a)+\dot a^2}+\dot a}.
$$
Dots denote wall proper time derivatives. The freely driven benchmark has $u(0)=0.000291666115$ and $u(0.0008)=0.000461987068$. Matching from emission fixes a common origin even when the inner lapse changes. There is no assertion about the donor evolution before this event.

## Crossing the dust

Write $M=M_c$ for the cloud's total spherical mass parameter in one copy. Require a vacuum collar from the cloud to the dust and $0\le M<\mu$. With $k=-dR/d\tau$ and $B_{i,o}=\sqrt{f_{M,\mu}(R)+k^2}$ respectively, the [dust jump](../../checkpoint_2026_12_15/return_wave/DONOR.md) gives
$$
 m=\frac{\mu-M}{2(B_{ie}+B_{oe})},\qquad
 B_o=B_{oe}+m(R_e^{-2}-R^{-2}),\qquad B_i=B_o+2m/R^2 .
$$
Indeed $B_i-B_o=2m/R^2$ and $B_i+B_o=(\mu-M)/(2m)$. Keeping the original dust rest mass would violate this matching. At $M=0$, $m=0.489057575$ and $\partial_M m=-1/(4B_{ie})=-0.051810294$.

Along the donor $du/d\tau=1/(B_o-k)$. Define $P=B_o-k$, $q=2m/R^2$ and the optical travel time $L=T_i+\int_R^{R_e}dr/f_M$. Differentiating the speed constraint and the two clock relations gives
$$
 \frac{d}{du}(R,k,\tau,T_i,L)=
 P\left(-k,\ G,\ 1,\ \frac{B_i}{f_M(R)},\ \frac1{P+q}\right),
 \qquad G=R+\frac{\mu+M}{2R^3}+\frac{2m^2}{R^5}.
$$
Start at $(R_e,k_e,0,0,0)$. Write $K=dL/du=P/(P+q)$. At the first ray with $M=0$, $R=4.694514653$, $\tau=0.001250910$, $T_i=0.0002619643$, $L=0.0002886792$ and $K=0.989750684$. The first mass derivatives of $R,L,K$ there are $-3.36\times10^{-9}$, $3.1319151\times10^{-7}$ and $0.0010746613$.

## Inverting the ray in matter

Write $b(r)$ for the nondecreasing enclosed mass fraction, zero below the cloud and one above. Use the [static solution](STATIC.md) with zero radial pressure, $F=f_0-Mb/r^2$ and lapse $N$ normalized to $\sqrt{f_M}$ in the collar. Define $C=1/(r^2 f_0)$ and the optical factor $D$ in the chart $x=\arctan r$. In the notation of the static calculation, our $M,C,D$ are its $q,1/H,K$ respectively. Then
$$
 D_M(r)=\frac{f_0}{N\sqrt F}
 =\frac{\exp\left[\tfrac12\int_r^{R_e}
 \frac{MC(s)b'(s)}{1-MC(s)b(s)}ds\right]}{1-MC(r)b(r)} .
$$
A vacuum hole inside the cloud has a constant redshift relative to the collar even though its enclosed mass vanishes. Inside the support one needs both the local mass and the integrated lapse. Using $f_M$ everywhere would miss these effects.

At each wall time solve for the required position $x_M=\arctan r_M$ on $T_i=0$. With $x_e=\arctan R_e$ and the [gate time](../synchronization/PREDICTION.md) $h=0.0007689402122$, the equations are
$$
 \int_{x_M}^{x_e}D_M(\tan y)\,dy=L(u(t),M),\qquad
 W_M=-h\dot x_M=\frac{h\dot u K}{D_M(r_M)} .
$$
The term from the donor to $R_e$ cancels on the two sides. $W_M$ is a local coordinate width for a fixed wall-time scale. Pure outgoing characteristic data here would use $\Phi_{T_i}=-\Phi_x/D_M$. At zero mass $x_0(0)=1.36065668735$, $r_0(0)=4.68848681022$, $W_0(0)=0.000162026577$. The last ray has $r_0(0.0008)=4.68461570719$.

For a fixed radial shape define
$$
 A(r)=C(r)b(r)+\tfrac12\int_r^{R_e} C(s)b'(s)\,ds,\qquad
 I(r)=\int_r^{R_e}A(s)\frac{ds}{1+s^2}.
$$
Here $A=\partial_M D_M|_0$. The first variations at zero mass are
$$
 \partial_M x_M=I(r_0)-\partial_M L,\qquad
 \partial_M r_M=f_0(r_0)\partial_M x_M,\qquad
 \frac{\partial_M W_M}{W_0}=\frac{\partial_M K}{K_0}-A(r_0).
$$
At activation $\partial_M K/K_0=0.00108579$. For support between $a_-=4.67$ and $a_+=4.690$, the integral in $A$ lies between $C(a_+)(1-b(r_0))/2$ and $C(r_0)(1-b(r_0))/2$ including the factor $1/2$. Thus the first width derivative is positive if less than 9.7% of the mass lies inside the initial front and negative if more than 9.9% does.

## A bound for every radial profile in the annulus

**Ordering.** Put $g(r)=\log(1-M C(r)b(r))$. Integration by parts gives
$$
 \log D_M(r)=-\frac12\left[g(r)+g(R_e)
   +\int_r^{R_e}\frac{M C'(s)b(s)}{1-M C(s)b(s)}ds\right].
$$
Since $C'<0$, increasing $b$ pointwise at fixed total mass increases $D_M$ weakly. The same holds for $\partial_M D_M$ by differentiating this expression. The donor depends only on total mass. Consequently the required $x_M$ is bracketed by placing all mass at $a_+$ (minimum) or $a_-$ (maximum), in the limit of smooth profiles. For an edge $a$ the limiting $D_M$ is $(1-M C(a))^{-1/2}$ at $r<a$ and $(1-M C(r))^{-1}$ at $r>a$. Width comparisons at an exact discontinuity need a choice of side. These limits bound optical integrals without assuming an independent material model for a distributional shell.

**Sign.** For the stated central emission data, $0.00029\le u\le0.000465$ and $0\le M<\mu$, a fixed shape and fixed $u$ give the conservative bounds
$$
 \boxed{0.00025\,u<\partial_M x_M<0.00106\,u.}
$$

1. On $4.69\le R\le R_e$, $0.489\le k\le0.51$, the jump gives $m<0.49$, $0.051<-\partial_M m<0.053$, $4.26<P<4.30$, $0<q<0.045$, $0<G<4.80$. The speed and radius cannot leave this box up to $u=0.000465$ since $|R_u|<2.2$, $0<k_u<21$. This also keeps the collar open.
2. The Jacobian of $(-kP,GP)$ with respect to $(R,k)$ has maximum absolute row sum below 10, using $0<P_R<0.01$, $P_k=-1$, $0<G_R<1$. At fixed $(R,k)$ the mass derivatives of $P,G$ have magnitudes below $6.3\times10^{-6},0.005$ respectively. The forcing in the differentiated two-variable equation is below $0.022$ in maximum norm. Zero initial variation gives $\max(|\partial_M R|,|\partial_M k|)\le0.022u e^{10u}<1.1\times10^{-5}$. Including this motion gives $|\partial_M P|<0.000018$, $0.00462<-\partial_M q<0.00483$. Hence $0.989<K<1$ and $0.00104<\partial_M K=(q\partial_M P-P\partial_M q)/(P+q)^2<0.00115$.
3. From the edge bounds $1\le D_M\le(1-0.002011 M)^{-1}$, so $0.969u<x_e-x_M\le u$. This puts the initial point below $a_+$ since $0.000222<x_e-\arctan a_+<0.000223$. The outer edge gives $\partial_M D_M\ge C(R_e)>0.00196$ in the collar and $\partial_M D_M\ge C(R_e)/2$ below it. Thus the integrated mass derivative from $x_M$ to $x_e$ exceeds $0.00098(0.969u+0.000222)>0.00141u$. The inner edge bounds it above by $0.002011u/(1-0.002011 M)^2$. Subtract $\partial_M L=\int_0^u\partial_M K\,du'$ and divide by $D_M(r_M)$ to obtain the displayed bounds.

## Comparing the scales

The table reports the first shift **as a fraction** of $W_0(0)$. The last column gives the delay in wall proper time if the initial front stays at $r_0(0)$, for a sample cloud with $b'\propto s^2(1-s)^2$, $s=(r-a_-)/(a_+-a_-)$. It solves $L(u(t),M)=\int_{x_0(0)}^{x_e} D_M\,dx$.

| $M$ | Minimum shift | Maximum shift | Sample delay |
| ---: | ---: | ---: | ---: |
| 0.01 | 0.00001182 | 0.00001584 | $1.218\times10^{-8}$ |
| 0.1 | 0.0001182 | 0.0001584 | $1.218\times10^{-7}$ |
| 1 | 0.001184 | 0.001585 | $1.219\times10^{-6}$ |
| 5 | 0.005954 | 0.007940 | $6.131\times10^{-6}$ |
| 9 | 0.01078 | 0.01432 | $1.110\times10^{-5}$ |

The limiting first slopes are 0.00118199 and 0.00158406 per mass unit. A shift of 1% of the old width occurs at $M\simeq6.29359$ for the inner edge and $8.35611$ for the outer edge. These masses are substantial fractions of the original gap mass. The latter exceeds the [radial stability threshold](STATIC.md) near the outer edge for a dynamical model of circular streams. The [earlier shift test](../synchronization/PREDICTION.md) varied a translated profile on a vacuum background. Its measured residuals cannot be assigned to the new matter backgrounds.

[Trajectory and map](timing.py) · [Replay checks](check_timing.py) · [Static optics](static_cloud.py)

Run the timing checker in this directory with the [pinned Python environment](../../docs/VERIFICATION.md). It compares the zero-mass limit with the original sampled labels and widths, checks both static clocks by radius quadratures, and tests the mass derivatives against fourth-order forward differences for three profiles. The sample delay uses cubic interpolation of wall time against $L$. The donor derivatives use complex steps. Numerical tests use 100 wall intervals and 200 radial intervals per profile. They supplement the analytic inequalities and carry no certified rounding error bounds.
