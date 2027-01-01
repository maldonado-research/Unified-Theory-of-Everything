# A geometric preparation also sends a signal

Can the [earlier deformation experiment](../../checkpoint_2026_12_30/phase/AXIAL.md) distinguish two spheres **from outside the matter**? Yes, in linear theory. Keep their initial particle distributions unchanged to first order. Apply the same compact axial change in extrinsic curvature inside each cloud. A common pulse leaves the cloud. After subtraction, the first possible difference at its leading edge measures one weighted integral of the hidden velocities.

Use the assumptions, angular pattern and optical radius of [the axial equations](AXIAL.md). Compare two $C^1$ distributions $f(E,J)$ with the same static metric and stress. We assume regular linear solutions and smooth background coefficients with bounded derivatives through order two on the strip of interest. Use $\Delta$ for differences between the two linear responses. Define
$$
 I(z)=\int \frac{d\mu_z(v)}{(1-v)^2},\qquad
 d\mu_z=(p_r/W)_*\left[f\,p_\perp^4\,d^3p/W^3\right].
$$
The subscript on the velocity map denotes pushforward. With $ds=N dz$ the spatial proper radius, prescribe
$$
 k_{ss}=0,\qquad k_{sa}=L X_a,\qquad
 k_{ab}=\tfrac12\partial_s(r^2 L)X_{ab},\qquad
 L=c(z_*-z)_+^p \quad\text{near the outer edge}.
$$
Take an integer $p\ge3$ and taper smoothly on the inner side within positive density. The spatial metric is unchanged and $K=\varepsilon k$. This is the earlier divergence-free trace-free pattern. Its density compensation $1-\varepsilon^2 k:k/(2\rho)$ has zero first variation. In particular the linear initial gravitational data are identical, and neither distribution has a linear change in the original frame.

At a fixed vacuum receiver $z_o$, let $d=t+z_*-z_o$ be small and positive. With $\mathcal E$ the coefficient of $X_{\hat a\hat b}$ in the **linear** angular tidal shear,
$$
 \boxed{\displaystyle
 \Delta\mathcal E=-\frac{c}{32}\frac{r_*}{r_o}
                 \frac{N_*^2}{N_o^2}\,d^p\,\Delta I(z_*)+O(d^{p+1}).} \tag{1}
$$
This measures the same contrast as the [material preparation](FRONT.md) with $b=1/[4(1-v)^2]$ and the same edge coefficient. It need not have the same common signal. The geometric initial data produce a direct gravitational wave even before any difference is considered. Subtraction is essential. The preparation is still internal. Equation (1) gives no reflection coefficient for an incident wave sent from vacuum.

## Variables and transport

In the notation of [the first-order system](AXIAL.md), $R=(h_t-h_z)/r$, $S=(h_t+h_z)/r$, $Z=r^4[\partial_t(h_z/r^2)-\partial_z(h_t/r^2)]/N^2$. On the initial slice in Regge–Wheeler gauge,
$$
 h_z=0,\qquad h_t=(r^2L)'/2,\qquad Z=-2r^2L,\qquad g=0 .
$$
Indeed the angular extrinsic curvature is $h_t X_{ab}/N$ and the mixed component $k_{za}$ is $-NZ X_a/(2r^2)$. The axial constraint gives $Z'+4h_t=0$. A prime means $\partial_z$. Dots below denote coordinate time derivatives. Use the time-differentiated system as in the axial calculation.

Set $\kappa=r'/r$, $n=N'/N$, $\beta=\kappa-n$, $u=p_r$, $w=p_\perp^2$, $v=u/W$ and $Y=X_{ab}P^aP^b$, raising angular momenta with the **unit sphere** metric. Thus $Y=r^2 X_{\hat a\hat b}p^{\hat a}p^{\hat b}$. Write $B=X^aP_a$ and $D=\{\cdot,E\}$ for static streaming. Define
$$
 F_1=\frac{N^2 f_E}{Er^2},\qquad
 G_\pm=-\frac{Y}{2r}\left(\frac{F_1}{1\mp v}+2f_J\right).
$$
Using $DB=N^2Y/(Er^2)$, $\{J,B\}=-2Y$ and $f_{P_z}=vf_E$ in the transport equation yields
$$
 (\partial_t+D)\dot g=(1-v)G_+\dot R+(1+v)G_-\dot S+
        vf_E B N^2\dot Z/r^4 . \tag{2}
$$
Along characteristics $DF_1=-2\beta v F_1$, $Df_J=0$ and
$$
 Dv=a=\frac{\kappa w-n(1+w)}{W^2}.
$$
In particular no second derivatives of the equilibrium distribution are needed. The angular derivative $DY$ is odd under reversal of both tangential momenta. Such odd terms vanish under the shear projection $\mathcal U$ in the axial equations, defined by $\mathcal U(g)X_{ab}=\int gP_aP_b\,d^3p/W$. For a scalar weight $M(u,w)$,
$$
 \mathcal U(Y M)=\frac{r^4}4\int M w^2\,d^3p/W .
$$

## Three projection identities

First,
$$
 \mathcal U(G_\pm)=rP_t .
$$
Indeed $r^2F_1=f_u/(vW)$ and $2r^2 f_J=2 f_w-f_u/u$ at fixed $z$. The resulting integrand before the factor $-r/8$ is
$2w^2 f_w/W\ \pm w^2 f_u/[W^2(1\mp v)]$.
Integration by parts leaves $-4wf/W$. This is the cancellation for a [traveling plane wave](NULL.md) in axial variables.

Second, the initial value of $\dot g$ at leading order will contain the mismatch
$$
 M_0=-Y(F_1+2f_J)/r-G_+-G_-=
       \frac{Y F_1}r\frac{v^2}{1-v^2}.
$$
Its projection after the particle transit is
$$
 \mathcal U\left(\frac{M_0}{1-v}\right)=-\frac{r}{4} I . \tag{3}
$$
Use $\partial_u[v/((1+w)(1-v))]=1/[W^3(1-v)^2]$ and integrate by parts.

Third, define the correction to transport along the outgoing ray by
$$
 C_1=\frac{-DG_+-(\kappa/2)(1+v)G_-}{1-v}.
$$
Then
$$
 \mathcal U(C_1)=-\frac{\kappa r}{2}P_t-\frac{r}{8}(I'+2nI). \tag{4}
$$
Here is a direct check. Discarding the odd term from $DY$ gives
$$
 C_1=-\tfrac12\kappa G_++\frac{Y F_1}{2r}H,\qquad
 H=\frac{a}{(1-v)^3}-\frac{(\kappa+2\beta)v}{(1-v)^2}.
$$
The last term projects to $r/8$ times the integral of $w^2 H f_u/(v W^2)$. At fixed physical momenta,
$$
 \partial_z f=(nW^2-\kappa w)f_u/u+2\kappa w f_w .
$$
Write $K_0=w^2/[W^3(1-v)^2]$. Adding $I'=\int K_0\partial_z f\,d^3p$ to that integral gives $\int (P f_u+Q f_w)d^3p$ with
$$
 P=\frac{w^2}{vW^2}\left(H+\frac{nv^2-a}{(1-v)^2}\right),\qquad
 Q=2\kappa w K_0.
$$
The apparent pole at $v=0$ cancels. Differentiating gives $\partial_u P+\partial_w Q=2n K_0$, proving (4). All integrations use $d^3p=\pi\,du\,dw$ after angular averaging. Boundary terms vanish by compact support and the powers of $w$.

## The short launch interval

Use $d=t+z_*-z$ throughout the outgoing strip, $e=z_*-z-t$, $H_0(d)=d_+^{p-1}$ and $\alpha=-cpr_*/2$. The initial data have $R=S=\alpha H_0(d)+O(d^p)$ at $t=0$, $\dot Z=0$,
$$
 \dot R=\alpha H_0'(d)+O(d^{p-1}),\qquad
 \dot S=-\alpha H_0'(d)+O(d^{p-1}),\qquad
 \dot g=-\frac{Y}{r}(F_1+2f_J)\alpha H_0(d)+O(d^p).
$$
These follow from the undifferentiated equations. The signs of $\dot R$ and $\dot S$ are opposite.

For use in the estimates, the differentiated metric equations are
$$
 \begin{aligned}
 (\partial_t+\partial_z)\dot R&=-N^2(\dot U+\dot Z/r^2)/r+\kappa\dot S,\\
 (\partial_t-\partial_z)\dot S&=-N^2(\dot U-\dot Z/r^2)/r-\kappa\dot R,\\
 \partial_t\dot Z&=2r^2\dot L_z+2r(\dot R-\dot S).
 \end{aligned} \tag{5}
$$
Here $\dot U=\mathcal U(\dot g)$ and $\dot L_z$ is the mixed current in the axial system. All estimates are uniform for $0\le d\le\delta$ on a fixed finite strip, with constants allowed to depend on the background and velocity gap. By the characteristic integral equations and bounded coefficients, all derivatives in (2), (5) on the right are $O(\delta^{p-2})$ initially and in the strip. Paths of $\dot S,\dot Z,\dot g$ spend at most $O(\delta)$ there. Thus
$$
 \dot S=-\alpha H_0'(e)+O(\delta^{p-1}),\qquad
 \dot Z,\dot g=O(\delta^{p-1}),\qquad
 \dot R=\alpha H_0'(d)+O(\delta^{p-1}).
$$
The last bound uses that $H_0'(e)$ acts on an outgoing ray for only $O(\delta)$.

Fix a constant $K$ sufficiently large compared with $1/(1-v_{\max})$. During $t\le K\delta$, integration of (2) gives
$$
 \dot g=\alpha\left[G_+H_0(d)+G_-H_0(e)+
                  M_0 H_0(d-(1-v)t)\right]+O(\delta^p). \tag{6}
$$
The factors may be taken at the current point. Along the particle path the derivatives of $d,e$ are $1-v,-(1+v)$. The displayed particular solutions leave exactly the initial mismatch. Their coefficients change by $O(\delta)$ along the short path because $E,J,f_E,f_J$ are constant there. The error in the argument transported back to the initial slice is $O(\delta^2)$. At this accuracy coefficients in the mismatch integral may also be fixed at $z_*$ by using $C^1$ regularity of $f$ **after** the momentum integration by parts in (3), or the following equivalent change of variables.

For precision in the last replacement, integrate at a fixed angular point in canonical momenta transported along the rays only over $t=O(\delta)$. If $f_E$ is Lipschitz the replacement is immediate. More generally at fixed physical momenta $f_E=f_u/(Nv)$, and the mismatch projection involves $f_u$ times a smooth factor times $H_0(d-(1-v)t)$. Integrate by parts in $u$ first. The velocity $v=u/W$ is independent of $z$, and both this power and its $u$ derivative are $O(\delta^{p-1})$. Replacing $f$ by its value at $z_*$ then costs $O(\delta^p)$ by the $C^1$ bound. This also covers a non-Lipschitz derivative at an energy cutoff.

Only the last term of (6) contributes to the leading shear contrast in the launch interval, by the first projection identity. On an outgoing ray set $\delta=d$. Integrating $H_0(d-(1-v)t)$ over time gives $d^p/[p(1-v)]$. From (3) its contribution to $\Delta\dot R$ is therefore
$$
 \frac{\alpha d^p}{4p}\,N_*^2\Delta I_*+O(d^{p+1}). \tag{7}
$$

## What survives along the rest of the ray?

For $t>K\delta$ the relevant past particle paths start at the front. Along them $e<0$ and there is room to integrate the other incoming and stationary paths from the front as well. Increasing $K$ by a fixed amount ensures these statements. At such points the second equation in (5) gives
$\dot S=-(\kappa/2)\alpha H_0(d)+O(\delta^p)$, since delay increases at speed two on that path.

Let $A(t,z)=\int_0^d\dot R(z-z_*+s,z)\,ds$ after launch. Then
$$
 A=\alpha H_0(d)+O(\delta^p),\qquad
 (\partial_t+D)A=(1-v)\dot R+O(\delta^p).
$$
For the latter bound, the derivative at fixed delay uses the first equation of (5), whose right side is now $O(\delta^{p-1})$. Subtract $G_+ A$ from $\dot g$ in (2). To order $\delta^{p-1}$ the residual source is
$$
 \alpha H_0(d)\left[-DG_+-(\kappa/2)(1+v)G_-\right]
          +vf_E B N^2\dot Z/r^4 .
$$
The last term is odd in transverse momenta. During propagation for $O(\delta)$, its angular factors change by $O(\delta)$, so its first contribution to the shear is $O(\delta^{p+1})$. More explicitly one may evaluate $\dot Z$ at the exact radial trajectory, independent of the azimuth of the tangent momentum. Freezing just $B$ incurs the stated error. Integrate the remaining terms in delay with $dt=dd/(1-v)$. Smooth factors along the path may again be frozen with error $O(\delta^{p+1})$ in the result. This gives
$$
 \dot U=rP_t A+\frac{\alpha d^p}{p}\mathcal U(C_1)+O(\delta^{p+1}). \tag{8}
$$

We record why feedback cannot alter (7) and (8) at this order. Throughout the strip $\dot L_z=O(\delta^p)$ by angular reversal of the leading terms of (6) and of $G_+A$ after launch. The launch shear contrast is $O(\delta^{p-1})$ for time $O(\delta)$ and later is $O(\delta^p)$ by (8) and the expansion of $A$. Subtracting (5) and integrating first gives $\Delta\dot R,\Delta\dot S,\Delta\dot Z=O(\delta^p)$ by Grönwall with identical initial metric data. Hence $\Delta A=O(\delta^{p+1})$ and $\Delta\dot Z=O(\delta^{p+1})$ by the stationary equation. Also $\Delta\dot S=O(\delta^{p+1})$ outside an $O(\delta)$ launch interval by its short integration time. Its integral on the outgoing ray is thus $O(\delta^{p+1})$. In (8) the common pressure multiplying $\Delta A$ is harmless.

By (4), the remaining propagation contribution to $\Delta\dot R$ is
$$
 \frac{\alpha d^p}{8p}
 \int_{z_*}^{z_o}(N^2\Delta I)'\,dz
 =-\frac{\alpha d^p}{8p}N_*^2\Delta I_* .
$$
Changing the lower limit by $O(d)$ costs $O(d^{p+1})$ since $I'$ is bounded. The upper endpoint vanishes in vacuum. **Propagation cancels half the launch term.** At the detector $\Delta\dot S=O(d^{p+1})$ and $\Delta h_z=O(d^{p+1})$, so the tidal contrast through this order is $\Delta\dot R/(2r_oN_o^2)$. Substitution of $\alpha$ proves (1).

## A pair with a nonzero signal

For the [explicit quadratic pair](../../checkpoint_2026_12_30/phase/SPHERE.md) let $x=N^2$, $a=6/5$ and $y_a=Y(a)$ in that note's inverse-lapse notation. Work per unit distribution multiplier. As $x$ approaches $a$ from below, the [fourth-moment formula](../../checkpoint_2026_12_30/phase/NOISE.md) gives
$$
 \Delta C=\frac{4y_a^2}{99a^5}(a-x)^9+O((a-x)^{10}).
$$
Indeed the term $4\sqrt{x}\,y^2\int_x^a (a-t)^8/(11t^{11/2})\,dt$ dominates. The inverse distribution coefficients satisfy $\Delta g_l=O((a-q)^{11/2-l})$ for $l=0,1,2$. On their support $w,u^2,J=O(a-x)$, hence $|\Delta f|=O((a-x)^{11/2})$. The absolute weighted measure is $O((a-x)^9)$ by momentum volume and $w^2$. Since the even part of $(1-v)^{-2}$ is $1+O(v^2)$, $\Delta I=\Delta C+O((a-x)^{10})$. Thus any launch edge sufficiently close to this cutoff on its inner side gives a nonzero leading contrast. The ninth power also indicates how small it can be.

[Exact and numerical checks](check_geometric.py) cover the three projections, the characteristic coefficients and independent integration of the propagated term. They test identities in the derivation. They do not compute the full emitted waveform.

[Summing all the velocity moments](SUM_RULES.md) gives an independent pressure formula for this signal and two integral constraints on any calibrated scan.
