# Why the scalar wave needs a separate matter law

**Even complete tensor propagation data on the spherical cloud do not determine the local scalar gravitational response.** One can change the angular compression law while preserving the background and the entire linear tensor equation. The same scalar initial data then require different spacetime curvature. This is a matter ambiguity in addition to the [optical ambiguity](../budget/INVERSE.md).

The [earlier prediction](../synchronization/PREDICTION.md) uses a scalar-type gravitational perturbation. A scalar harmonic labels a combination of metric components and matter motion. It cannot be propagated as a minimally coupled test scalar. Below we compute a mixed-order source and a short-time matter response. Propagation of the corrected metric through the dust to the receiver remains open.

## A direct counterexample with identical tensor data

Use the [elastic action](ELASTIC.md) with the same density $\rho$, tangential pressure $p$, modulus $G$ and geometry in two models. Vary only $c$, for example from $1/3$ to $2/3$. The functions of $n$ that change are
$$
 (\rho+p-G)\frac{n^{1+c}-1}{1+c}.
$$
At $n=1$ their values and first derivatives agree. Their second derivatives differ by $(\rho+p-G)\Delta c$. The static Einstein equations and the tensor response are identical, since a tensor perturbation has $\delta n=0$. Both versions obey the interior principal-speed tests there. The edge obstruction in that calculation still applies.

Take a harmonic $Y$ of degree $\ell\ge2$ with $\widehat\Delta Y=-kY$, $k=\ell(\ell+2)$. Use the [static geometry](../budget/STATIC.md) and write the linear perturbation in longitudinal gauge as
$$
 h=Y\big[-2N^2 A\,dT^2+2B\,dT\,dr+2C\,dr^2/F+2r^2 H\,d\Omega_3^2\big].
$$
All coefficients below are per unit angular amplitude. The scalar-type angular trace-free metric coefficient and the two orbit-angular coefficients vanish. This fixes the scalar coordinate freedom for $\ell\ge2$ because both the trace-free harmonic Hessian and the gradient are nonzero as fields. Use identical material labels and velocities in both models. Denote the amplitude of $\delta\log n$ by $Z$. Since $n=1$ throughout the background, this perturbation is gauge invariant. For initially undisplaced labels in the specified gauge, $Z=-3H$.

The difference in mixed stress is purely angular, $\Delta(\delta T^i{}_j)=(\rho+p-G)\Delta c\,Z Y\delta^i{}_j$. In particular the initial Hamiltonian and momentum constraints see equal sources for identical data. On any such common constrained slice, the spacetime Ricci scalars required by evolution differ. The trace of $G_{ab}-6g_{ab}=\kappa_5^2 T_{ab}$ gives
$$
 \boxed{\Delta(\delta\mathcal R)=-2\kappa_5^2(\rho+p-G)\Delta c\, ZY.} \tag{1}
$$
Compare at equal material labels. Their common displacement cancels the term from sampling the background curvature at shifted radii. The intrinsic metric on a slice does not fix the second time derivatives in (1).

For a dilute cloud of mass $M$ and angular amplitude $\delta$, (1) first contributes at order $M\delta$. Thus its coefficient uses just the zeroth-mass metric perturbation. At the midpoint of the launch band below, $H(0)=-1.05988649$. Take $G=\rho/4$, $p/\rho=r^2/[3(1+r^2)]$ at this order and initially undisplaced labels. The curvature difference per $\kappa_5^2\rho\delta Y$ is **$-2.26565$**. This compares local evolution equations on common initial data. The construction below does not fix a boundary signal. In particular the vanishing of a local density coefficient in the tensor equation at $G=\rho/4$ leaves this scalar sensitivity intact.

### Why common constrained data exist locally

On a compact interval of the static slice inside matter, give both materials the identity labels and zero velocity relative to the slice normal. This choice permits nonzero shift. The linear energy perturbation per $Y$ is $-\rho C-3(\rho+p)H$ and the momentum density vanishes. Both follow by differentiating the elastic action at $b=n=1$. The background extrinsic curvature vanishes. For the intrinsic four-dimensional scalar curvature, put $V=-6H'+6(C-H)/r$. Linearizing the Hamiltonian constraint gives
$$
 \begin{aligned}
 F V'+(3F/r+F'/2)V+\frac{k}{r^2}(2C+4H)
 +\frac{3F'}r C -6\left[\frac{2(1-F)}{r^2}-\frac{F'}{2r}\right] H
 =2\kappa_5^2[-\rho C-3(\rho+p)H] .
 \end{aligned}
$$
The first three terms are the spatial divergence of $D_j h^j{}_i-D_i\operatorname{tr}h$ divided by $Y$. The last two on the left come from raising the indices of the spatial Ricci tensor, whose radial and angular eigenvalues are $-3F'/(2r)$ and $2(1-F)/r^2-F'/(2r)$. For any given $C$ this determines $H''$ with nonzero coefficient $-6F$.

Write the extrinsic curvature perturbation as $\delta K^r{}_r=a_K Y$, $\delta K^r{}_i=t_K\widehat D_iY$, $\delta K^i{}_j=b_K Y\delta^i{}_j$ with angular indices $i,j$. Symmetry fixes the remaining entries. Its momentum equations are
$$
 -3b_K'+3(a_K-b_K)/r-kt_K/(Fr^2)=0,\qquad
 t_K'+(3/r-F'/(2F))t_K-a_K-2b_K=0.
$$
Specify $a_K$ freely. One value each of $H,H',b_K,t_K$ determines the solution locally by regular linear radial equations. In particular take the free functions and starting values from the vacuum pulse, holding them fixed as the cloud mass increases from zero. Continuous dependence recovers that pulse at zero mass. Thus both laws admit identical linear constraint data and (1) can be evaluated on those data. This local argument does not impose regularity at the center or matching at the dust.

## Driven response of a second material

For a separate calculation consider a continuum of fluid layers, free of radial pressure even under motion. Set $\nu=\log N$, $\lambda=F'/(2F)$, $w=p/\rho=r\nu'/3$ on matter. Primes mean $\partial_r$ and dots mean $\partial_T$. Denote the radial label by $X$ and the three angular labels by $\Theta^i$. Define
$$
 s_a=\frac{\partial_a X}{|dX|},\quad a_r=\frac{|dX|}{\sqrt{F(X)}},\quad
 n=\sqrt{\det\big[X^2 (g^{ab}-s^a s^b)\partial_a\Theta^i\partial_b\Theta^j
 \gamma_{jk}(\Theta)\big]},
$$
with $\gamma$ the unit sphere metric. All four label gradients span a spacelike subspace and $u$ is its future unit normal. Here the angular gradients are projected onto the layers, a change from the elastic action. Take
$$
 I_m=-\int \sqrt{-g}\, W\,d^5x,\qquad
 W=a_r\left[\rho(X)+(\rho(X)+p(X))\frac{n^{1+\sigma}-1}{1+\sigma}\right],\qquad 0\le\sigma\le1 .
$$
The reference $F(X)$ is held fixed under variation. The metric derivatives of $\log a_r$ and $\log n$ are half the radial and tangential covariant projectors, respectively. For the latter use the full four-label Gram determinant divided by the radial factor. Hence the stress is
$$
 T_{ab}= W u_a u_b+(n W_n-W)(g_{ab}+u_a u_b-s_a s_b).
$$
The radial pressure vanishes since $a_r W_{a_r}=W$. On the identity map $a_r=n=1$ the energy and pressure are exactly $\rho,p$. Radial equilibrium is $\rho\nu'=3p/r$. Within matter, conservation gives the material equations by diffeomorphism invariance and independence of the labels. The linear tensor shear response vanishes for every $\sigma$. Here $\sigma$ is a local derivative of pressure with respect to energy at fixed layer spacing. It does not ensure stability of the layer positions.

### Conservation and coupling to the metric

Write $X=r-\xi Y$, $\Theta^i=y^i-\eta\widehat D^iY$ to first order, with $y^i$ angular coordinates. The amplitudes of $\delta\log a_r$ and $\delta\log n$ are
$$
 Z_r=-C-\xi'+\lambda\xi,\qquad Z=-3H-3\xi/r+k\eta .
$$
Both vanish on a pure change of coordinates of the reference solution. The mixed stress components in longitudinal gauge are
$$
 \begin{aligned}
 -\delta T^T{}_T/Y=d&=\rho Z_r+(\rho+p)Z-\rho'\xi,\\
 \delta T^i{}_j&=c_p Y\delta^i{}_j,\quad
 c_p=p Z_r+\sigma(\rho+p)Z-p'\xi,\\
 \delta T^T{}_r/Y=q&=\rho(\dot\xi/F+B)/N^2,\qquad
 \delta T^r{}_T/Y=R=-\rho\dot\xi,\\
 \delta T^T{}_i&=j\widehat D_iY,\qquad j=(\rho+p)r^2\dot\eta/N^2,\\
 \delta T^r{}_i&=t\widehat D_iY,\qquad t=p\xi.
 \end{aligned}
$$
Quotients by $Y$ mean harmonic coefficients. The radial diagonal is zero. The reverse components follow from symmetry of the covariant tensor. In particular setting all mixed stress changes to zero would already conflict with symmetry when $\rho B\ne0$.

With $L=\nu'-\lambda+3/r$, the three nontrivial projections of the perturbed conservation equation are
$$
 \begin{aligned}
 \dot d &= R'+L R+kN^2 j/r^2-\rho\dot C-3(\rho+p)\dot H,\\
 0 &= \dot q+\nu'd-3c_p/r-kt/(Fr^2)+\rho A'-3p H',\\
 0 &= \dot j+t'+Lt+c_p+(\rho+p)A+p C .
 \end{aligned}
$$
The metric terms come from varying the connection. The energy row holds identically. In the radial row the coefficients of $Z_r$ cancel by equilibrium. In the angular row the $\xi'$ terms cancel. The result at each radius is
$$
 \begin{aligned}
 0&=\frac{\ddot\xi+F\dot B}{FN^2}
  +\left(\nu''+\frac{\nu'}r-\frac{k w}{Fr^2}\right)\xi
  +(1+w)(\nu'-3\sigma/r)Z+A'-3w H',\\
 0&=\frac{r^2}{N^2}\ddot\eta+A+\nu'\xi+\sigma Z .
 \end{aligned} \tag{2}
$$
For a prescribed metric these are ordinary differential equations for the two displacements. A finite-mass self-gravitating evolution would have to solve the metric too.

### Removing high derivatives of the incoming wave

Scale the background density toward zero at fixed smooth shape and finite degree. The leading matter response per unit density uses $F=N^2=f=1+r^2$ and $w=r^2/(3f)$. Its stress then supplies part of the source at mixed order. The [vacuum scalar reconstruction](../../checkpoint_2026_12_15/scalar/BULK_TEST.md) with $m=k-3$, $J=1/(2rm)$, $\Omega=m r^{3/2}\Phi$, $x=\arctan r$ gives
$$
 \begin{aligned}
 H&=J[(m/(3r^2)-1)\Omega+\Omega_x/r],&
 B&=2J(\dot\Omega'-r\dot\Omega/f),\\
 A&=-J[\ddot\Omega/f+(r+2/r)\Omega'+(2m/(3r^2)-1)\Omega],&
 C&=-A-H .
 \end{aligned}
$$
Here $\ddot\Omega/f=f\Omega''-(r+3/r)\Omega'+(1-m/r^2)\Omega$. The angular divergence forcing in the original Ward system is $\rho A-pH$, generally nonzero.

Change displacement variables by
$$
 \xi=\zeta+fJ(\Omega/r-\Omega'),\qquad
 \eta=\psi+J\Omega/r^2 .
$$
This removes both $H$ from $Z=k\psi-3\zeta/r$ and all second and third master derivatives from (2). The radial strain becomes $Z_r=2kJ\Omega/(3r^2)-\zeta'+r\zeta/f$. In variables $(\zeta,Z)$ the system is
$$
 \boxed{
 \partial_T^2\binom{\zeta}{Z}+
 \begin{pmatrix} a&b\\ 2m/r&d_0\end{pmatrix}\binom{\zeta}{Z}
 =
 \binom{2kfJ(\Omega_x-r\Omega)/(3r^2)}{fk\Omega/(3r^5)} ,
 } \tag{3}
$$
$$
 a=(6-k)/3,\quad b=f^2(1+w)(r/f-3\sigma/r),\qquad d_0=k f\sigma/r^2-3b/r .
$$
Even the first master derivative drops out of the compression forcing. This avoids numerical differentiation of the waveform to high order. If the two transformed displacements and velocities start at zero, $\ddot Z(0)=fk\Omega(0)/(3r^5)$. The pressure ratio at a material label changes by
$$
 \Delta_{\rm label}(p/\rho)=(1+w)(\sigma-w)Z .
$$
Thus changing the compression law can change even the sign of this observable.

### Fixed-degree instability test

In $(\zeta,\psi)$ variables the matrix is symmetric after weighting by the positive kinetic metric $\operatorname{diag}(1/f,k(1+w)r^2)$. Its determinant, unchanged by the transformation to (3), is
$$
 \det=\frac{k}{3r^2}\left[\sigma f(12f-m)-r^2(4r^2+3)\right].
$$
For $\ell=20$, $m=437>12f$ throughout $4.67<r<4.69$. There is a negative eigenvalue for **every** $\sigma\ge0$ there. A radial corrugation of a layer under positive tangential pressure can grow. At large $k$ the negative eigenvalue is asymptotic to $-k/3$ for fixed $\sigma\ge0$, by the trace and determinant. This rules out a degree-independent stability estimate with ordinary fixed-order Sobolev norms in this dilute test. It gives no instability theorem for other matter laws, coupled finite-mass evolution or a bounded launch interval with only a single prescribed harmonic.

## Numerical experiment

Use [preparation A](../budget/COST.md) on the launch slice and $x_0=(x_F+x_L)/2$, so $r_0=4.68655049$. Evolve forward to $T=(x_F-x_L)/2=8.4287224\times10^{-5}$. The entire past cone at that radius uses only the common observed band. In this separate sheet experiment set $\zeta,Z,\dot\zeta,\dot Z$ to zero initially. This **prepares nonzero physical displacements** correlated with the wave. It differs from the undisplaced initial condition used in (1). Neither is derived from evolving the clock material through the switch.

| $\sigma$ | Homogeneous growth rate in $T$ | Final $Z$ | Final change in $p/\rho$ at fixed label |
|---:|---:|---:|---:|
| 0 | 16.813 | $7.3560782\times10^{-9}$ | $-3.0930\times10^{-9}$ |
| 1/3 | 11.859 | $7.3560775\times10^{-9}$ | $1.4082\times10^{-10}$ |
| 1 | 8.133 | $7.3560760\times10^{-9}$ | $6.6084\times10^{-9}$ |

Entries in the last two columns are linear harmonic coefficients per unit marker amplitude. Even the largest growth exponent in these three examples is below $0.00142$ during this interval. These numerical results are local to the cloud. They cannot be compared directly with an expansion contrast at the receiving wall.

[The standalone check](check_scalar.py) differentiates the five-dimensional covariant conservation law in a zonal chart, reduces the displacement equations, verifies the matrix and curvature inputs and integrates (3). The forward wave and its first spatial derivative use trapezoids on the two characteristics. An independent leapfrog comparison at 640 time intervals gives peak-scaled differences below $3\times10^{-7}$ and $8\times10^{-6}$ respectively. The forced oscillator convolution uses Simpson quadrature in its two eigenmodes and agrees with a DOP853 solve of the same sampled forcing to within $5\times10^{-8}$ relatively. Comparing 160, 320 and 640 time intervals changes the reported displacements and pressure response by less than $2\times10^{-7}$ relatively. These are numerical controls, without a rigorous bound on continuum errors.
