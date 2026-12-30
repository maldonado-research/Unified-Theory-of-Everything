# Which part of a stress change reaches the vacuum?

A vacuum solution provides a test of the full conserved matter response. A second calculation below uses just the radial and angular momenta and their flux. It keeps the radial transport of angular momentum, including the change at a density edge.

## A weak form of the scalar Einstein source

Use the metric, stress and source $\mathcal P$ of [the mixed-order equations](../../checkpoint_2026_12_19/compression/EINSTEIN.md). Thus $f=1+r^2$, $x=\arctan r$, $k=\ell(\ell+2)$, $m=k-3>0$. Take the difference of two material models with the same equilibrium and incident wave, with no initial differences or free gravitational perturbation. Use a Laplace frequency $s$ with sufficiently large real part, suppress hats and keep the stress compactly supported inside a regular annulus. Write $\tau=3c-ka$ for the angular stress trace. The test $y$ may be any solution of
$$
 y_{xx}=(s^2+V)y,\qquad V=f(k+3/4-r^2/4)/r^2
$$
throughout the material. Reconstruct its vacuum metric by
$$
 \Omega=m r^{3/2}y,\quad U=(\Omega'-r\Omega/f)/(rm),\quad H=\Omega/(6r^3)+fU/(2r),
 \quad C=(rfU)'/(2r)-2H,\quad A=-C-H,\quad B=-sU.
$$
The prime is $\partial_r$. The minus sign in $B$ comes from the time weight $e^{-sT}$ of the test. The bilinear identity is
$$
 \boxed{\int dx\, y\,\frac{\mathcal P}{m r^{3/2}}
 =\frac{6}{km}\int dr\, r^3\left[-A d-\frac{s^2 U S}{f}+C p_r+H\tau\right].}
$$
The bracket is half the metric contraction with the contravariant stress difference per unit angular norm $\int Y^2d\Omega_3$, since $T^{Tr}=sS Y/f$. There is no complex conjugation. Each separate stress can have metric-dependent connection terms in its conservation equations. The identity applies after these cancel.

For a receiver outside the material choose $y=G_s(x_o,x)$, the Green kernel of $-\partial_x^2+s^2+V$ with the prescribed vacuum continuation. The left side then equals the received master difference. With left and right decaying solutions $Y_-,Y_+$ on the [extended strip](../../checkpoint_2026_12_27/quiet/THEORY.md), take
$$
 G_s=\frac{Y_-(\min(x,x_o))Y_+(\max(x,x_o))}
 {Y_{-,x}Y_+-Y_-Y_{+,x}} .
$$
This works for either propagation direction. An extension chosen for the direct signal has physical meaning only before returns from the modified region. Transmission through additional matter requires its own calculation.

### Derivation and independent weights

Conservation gives
$$
 d=-S'-3S/r+kfJ/r^2,\quad
 \tau=rs^2S/f^2+r p_r'+r^2(d+p_r)/f+3p_r-kt/(fr),
 \quad 2ma=\tau+3s^2J+3t'+9t/r .
$$
Substitute into both sides, including $dx=dr/f$ on the left. For each $X=S,J,p_r,t$ and each integrand $I$ take $\partial_X I-(\partial_{X'}I)'$. Eliminate $f^2y''=(s^2+V)y-2rfy'$ and its derivative. Both sides yield $\int dr\,(D_S S+D_J J+D_p p_r+D_t t)$, with $R=r^2$ and
$$
\begin{aligned}
D_S&=\frac{\sqrt r}{2mf^2}\left[2r(2+3R)y_x+(2Rs^2+3R^2+13R+6)y\right],\\
D_J&=\frac{6rfy_x+[k(2+3R)+3f^2+3Rs^2]y}{m\sqrt r},\\
D_p&=-\frac{r^{3/2}}{2mf}\left[2ry_x+(R+3)y\right],\\
D_t&=-\frac{\sqrt r}{2mf}\left[6ry_x+(2k+3f)y\right].
\end{aligned}
$$
Weak derivatives include all edges. Dropping the angular Hessian before using conservation would restrict this result to a smaller class of sources.

## Why the metric pairing contains a shift product

The stress contraction follows from varying the matter action against the test metric. For a particle at fixed spatial covariant momenta the mass shell gives $\delta\mathcal H=-\delta g_{ab}p^a p^b/(2p^T)$, with $\mathcal H=-p_T$. Variation in the incident wave acts both on the particle distribution and on this metric derivative. The fixed-state second derivative is called the contact term here. Changes to the volume and raising of stress indices that depend only on the common equilibrium cancel upon subtraction.

Divide the metric-dependent action densities by $r^3\rho$ per unit solid angle. In this paragraph let each metric coefficient include $Y$ and be a linear combination of the incident and test perturbations. Put $v^2=r^2/f=3w$. The stream action at fixed canonical phase coordinates with $p_r^{\rm particle}=0$ contains
$$
 -\frac{\mathcal H}f=
 -\sqrt{\left(1+2A+\frac{B^2}{1+2C}\right)
             \left(1-v^2+\frac{v^2}{1+2H}\right)} .
$$
The first factor comes from the squared lapse, the second from the squared spatial energy. In the [soft layer action](../../checkpoint_2026_12_18/medium/SCALAR.md) at fixed identity labels, $n=(1+2H)^{-3/2}$ and the radial label norm cancels the shift dependence of the volume element. Its metric expression is
$$
 -\sqrt{1+2A}\,[1+w-w(1+2H)^{3/2}].
$$
The mixed derivative of stream minus layer at zero, with $Y^2$ removed, is therefore
$$
 -B_{\rm in}B_{\rm test}-v^2(5-v^2)H_{\rm in}H_{\rm test}.
$$
The test shift already carries the opposite time sign. This contact term belongs to the action calculation. The following direct flux calculation includes that physics in the perturbed particle velocities, so adding it there would count it twice.

## An independent calculation from particle fluxes

For a stream of unit rest mass the canonical momentum magnitude on the unit sphere is $L=r^2$, $p_T=-f$, $p^T=1$ in equilibrium. The number per $dr\,d\Omega_3$ is $r^3\rho/f$ after averaging directions. Use $A,B,H$ here for the **incident** metric, with $B=+sU$. At fixed covariant momenta the perturbed Hamiltonian and its derivatives at the circular orbit, with the harmonic stripped off, are
$$
 h=fA-r^2H,\qquad h_r=fA'-r^2H'+2rH/f,\qquad h_L=A-(2-r^2/f)H,\qquad h_{p_r}=-fB .
$$
In particular $h_r$ differentiates before putting $L=r^2$. Write $\langle\cdot\rangle$ for the uniform sum over $n=-\ell,-\ell+2,\ldots,\ell$ divided by $\ell+1$, and put $N=in$, $z=s+N$. The radial displacement $\xi$, change of angular momentum magnitude $j$ and longitudinal angular displacement $\theta$ follow from Hamilton's equations along the orbit,
$$
 zj=-Nh,\qquad (z^2+4)\xi=2j/r-fh_r-fzB,\qquad z\theta=-2\xi/(rf)+j/(r^2 f)+h_L .
$$
The perpendicular angular displacement contracted against the final harmonic gradient is
$$
 U_\perp=-\frac{2h}{r^2}\left\langle\frac N z\right\rangle .
$$
Indeed the unit-sphere Jacobi kernel $\sin u$ multiplies the parallel-transported perpendicular gradient correlation $-2\mathcal C'(u)/\sin u$, where $\mathcal C(u)=\langle e^{-Nu}\rangle$. The force is $-h/r^2$ times the initial gradient. Integrating in lag $u$ against $e^{-su}$ gives this sign.

Using the canonical particle measure, each mixed stress density $\sqrt{-g}\,T^a{}_b$ is the moment of $p^a p_b/p^T$. The radial coordinate velocity varies by $z\xi$ and has zero background. For angular momentum the test function is $p_i\widehat D^iY$. Its longitudinal momentum change gives $-Nj$ and advancing the position gives $r^2N^2\theta$ because the final harmonic carries the opposite frequency. Perpendicular momentum and position changes combine to $r^2$ times the convective derivative of $\delta y_\perp\cdot\widehat D_\perp Y$. The angular average kills the transport part by invariance of the equilibrium directions. Finally, the radial shift of the particle changes the test at fixed coordinate radius. The resulting coefficients are
$$
\begin{aligned}
 S_{\rm stream}&=\frac{\rho}{s}\langle z\xi\rangle,&
 t_{\rm stream}&=-\frac{\rho r^2}{fk}\langle N z\xi\rangle,\\
 J_{\rm stream}&=\frac{\rho}{fks}\left[\langle-Nj+r^2N^2\theta\rangle+r^2sU_\perp\right]
 -\frac1{r^3ks}\left(\frac{r^5\rho}f\langle-N\xi\rangle\right)' .
\end{aligned}
$$
Here $\int |\widehat D Y|^2=k\int Y^2$. The equilibrium moments used in these three projections vanish, so the volume variation contributes zero. In particular the last term pairs with $D_J$ as
$$
 \int dr\,\frac{r^5\rho}{fks}\langle-N\xi\rangle (D_J/r^3)' .
$$
The soft layer has $S=\rho\xi_{\rm layer}$, $J=(1+w)\rho r^2\eta_{\rm layer}/f$, $t=wS$, $w=r^2/(3f)$, with displacements from [equation (2)](../../checkpoint_2026_12_18/medium/SCALAR.md) at $\sigma=0$. Both responses have $p_r=0$ to this order. Subtract the layer moments from the stream moments and use $dM=2r^3\rho\,dr/3$.

[Exact checks](check_reciprocity.py) verify the two weak reductions and the contact Hessian symbolically, then compare these moments against [the metric pairing](kinetic.py) for the four incident and test basis pairs at each of four $(\ell,r,s)$ values. These finite comparisons check the normalization and edge term. They do not establish convergence of a time evolution or stability at finite cloud mass.
