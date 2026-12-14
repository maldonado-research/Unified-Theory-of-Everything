# Tensor waves at the moving wall

The post-pulse shell model admits a linear sector in which the metric carries waves, the wall reflects them and no perturbation of the material variables is required. The reason is specific to tensors on the three-sphere. A shear of the metric leaves the local volume unchanged to first order. The [internal oscillators](../../checkpoint_2026_12_13/bath/ACTION.md) couple to that volume and to the scalar field, with no preferred spatial direction. There is no analogous decoupling argument here for scalar or vector perturbations.

## Geometry and orientation

Take five-dimensional Einstein gravity with AdS length one, $\Lambda_5=-6$ and signature $(-++++)$. Use [two identical interior copies and positive tension](../../checkpoint_2026_12_12/first_echo/SOURCES.md) with $\kappa_5^2\sigma=6$. After the last incident ray assume a vacuum region on each side of the wall. On the spherical background in the static region write

$$
ds^2=-F(r)\,dT^2+F(r)^{-1}dr^2+r^2\gamma_{ij}dy^i dy^j,\qquad
F(r)=1+r^2-\mu/r^2,\qquad \frac{dx}{dr}=\frac1F .
$$

Here $\gamma$ is the unit round metric on $S^3$, $T$ is static time and $x$ is the tortoise coordinate, unrelated to the storage amplitude in the earlier study. The background mass $\mu$ is constant. The portion retained lies at smaller radii than the wall. In the vacuum continuation down to the black-hole horizon, $r_h^2=(\sqrt{1+4\mu}-1)/2$ and $-\infty<x\le x_b(T)=x(a(t))$. The [first-turn bounds](../../checkpoint_2026_12_13/bath/TURN.md) give $\mu<9.402$, $a>4.542$, hence $r_h<1.62<a$ throughout that interval. There is no AdS boundary at infinity in this domain.

Use wall proper time $t$ for dots, $H=\dot a/a$ and $\beta=\sqrt{F(a)+\dot a^2}$. The wall velocity and unit normal pointing **into** a retained copy have components in $(T,r)$

$$
U=(\beta/F,\dot a),\qquad n=(-\dot a/F,-\beta).
$$

Take $K_{ab}=q_a{}^A q_b{}^B\nabla_A n_B$ for induced metric $q$. The reflection-symmetric Israel condition reads

$$
K^a{}_b=-\frac{\kappa_5^2}{2}\left(S^a{}_b-\frac{S}{3}\delta^a{}_b\right),\qquad
S^a{}_b=\sigma\,\mathrm{diag}(-1-e,p-1,p-1,p-1).
$$

Here $e,p$ exclude the tension and are measured in units of $\sigma$. For the earlier volume law they are $e=V+u^2/2+R$ and $p=-V+u^2/2+R/3$, with $u=\dot\phi$ and $R$ including the interaction and the oscillator energy densities. The spatial and temporal equations give

$$
-\frac{\beta}{a}=-(1+e),\qquad
-\frac{\ddot a+F'(a)/2}{\beta}=-1+2e+3p .
$$

Thus the positive junction branch and the pressure term agree with the previous evolution,

$$
H^2+a^{-2}=\mu/a^4+e(2+e),\qquad
\dot H=a^{-2}-2\mu/a^4-3(1+e)(e+p).
$$

The temporal equation holds at $H=0$ without dividing by $H$. The vacuum Codazzi condition is $\dot e+3H(e+p)=0$. Storage leakage transfers energy within the material and respects this identity.

## Tensor harmonics and the bulk equation

Write $D_A$ for the derivative on the $(T,r)$ metric and $\widehat D$ for the unit sphere derivative. For a real transverse traceless (TT) tensor harmonic $Q_{ij}$ use

$$
\widehat D^i Q_{ij}=Q^i{}_i=0,\qquad
-\widehat D^2 Q_{ij}=(L-2)Q_{ij},\qquad L=\ell(\ell+2),\quad \ell\ge2.
$$

This is the rough Laplacian. One way to check the shift is to use $S^3=(SU(2)_L\times SU(2)_R)/SU(2)_{\rm diag}$. For spin $s$ under the diagonal group, the horizontal Casimir on the unit sphere is $2[j_L(j_L+1)+j_R(j_R+1)]-s(s+1)$. Squared differences of left and right generators equal twice the sum of their individual squares minus the squared diagonal generator. The scalar eigenvalue fixes the unit radius normalization. Traceless symmetric tensors have $s=2$. The representations with $j_L+j_R=\ell$, $|j_L-j_R|=2$ have no spin-one component for the divergence, and yield $L-2$ with total multiplicity $2(\ell+3)(\ell-1)$. In the remaining spin-two representations the difference is 0 or 1. For $\ell\ge2$ these components are filled by traceless scalar Hessians or symmetrized derivatives of transverse vectors respectively. Their divergences multiply the corresponding gradient by $2(3-L)/3$ or the transverse vector by $(3-L)/2$, both nonzero. This uses the multiplicity-one diagonal spin decomposition.

Let the metric perturbation be $k_{ij}=2r^2h(T,r)Q_{ij}$, with other components zero. Its tensor amplitude is gauge invariant since an infinitesimal diffeomorphism contributes only a trace and symmetrized derivatives to the angular metric. These have zero TT projection by integration by parts. A displacement normal to the wall is a scalar and likewise gives no tensor harmonic. The full five-dimensional trace and divergence of $k$ vanish. In the Einstein background $R_{AB}=-4g_{AB}$, the TT variation of $R_{AB}+4g_{AB}$ is

$$
-\tfrac12\left(\Box_5 k_{AB}+2R_{ACBD}k^{CD}\right).
$$

In the angular block, $\Gamma^i{}_{Aj}=D_A r\,\delta^i{}_j/r$ and $\Gamma^A{}_{ij}=-rD^A r\,\gamma_{ij}$ for base indices $A$. They give

$$
\frac{\Box_5 k_{ij}}{2r^2}=
\left(D^2h+3\frac{Dr\cdot Dh}{r}-\frac{L-2+2F}{r^2}h\right)Q_{ij},\qquad
\frac{2R_{imjn}k^{mn}}{2r^2}=-\frac{2(1-F)}{r^2}hQ_{ij}.
$$

The other blocks vanish by angular trace and divergence. The curvature contribution restores the missing two units in the angular eigenvalue. The resulting equation is

$$
D_A(r^3 D^A h)-L r h=0,\qquad
\boxed{h_{TT}-r^{-3}\partial_x(r^3 h_x)+\frac{FL}{r^2}h=0}.
$$

The quadratic bulk functional per real harmonic, up to a positive constant, is $\frac12\int r^3[h_T^2-h_x^2-FLh^2/r^2]\,dx\,dT$. The metric perturbation itself breaks spherical symmetry. Using fixed $\mu$ in the **background coefficients** is justified at linear TT order. The backreaction of wave energy on spherical quantities starts beyond this calculation.

## Why the boundary is Neumann

In a pure TT perturbation keep the scalar fields, material velocity, conserved current and internal labels at their background values. The induced determinant variation is proportional to $Q^i{}_i=0$ at every time. The density marker and the expansion of the comoving velocity therefore have zero variation. A homogeneous scalar's wave operator depends on the spatial metric only through its volume element. The internal pair equations and the scalar leakage and transfer laws still hold, and a spatially uniform pressure gives no tangential acceleration. Thus the scalar and material stresses have no mixed-index tensor perturbation. This conclusion assumes the perfect material stress of the [current model](../../checkpoint_2026_12_13/bath/ACTION.md). Shear viscosity, free streaming, strain energy, intrinsic curvature couplings and anisotropic incident stresses would require separate checks.

At the wall $q_{ij}=a^2(\gamma_{ij}+2hQ_{ij})$. The angular block is $K_{ij}=\tfrac12 n^A\partial_A [r^2(\gamma_{ij}+2hQ_{ij})]$. Raising one index with the **perturbed** metric cancels the term proportional to $h\,n^A\partial_A r$. Consequently

$$
\delta K^i{}_j=(n^A\partial_A h)Q^i{}_j,\qquad
n^A\partial_A h=-\kappa_5^2\pi_T/2
$$

if $\delta S^i{}_j|_{\rm TT}=\pi_T Q^i{}_j$ in physical stress units. In our case $\pi_T=0$. Both tension and isotropic pressure do vary in the covariant spatial stress through $q_{ij}$, but neither produces a mixed-index tensor source. With $v=dx_b/dT=\dot a/\beta=H/(1+e)$,

$$
n^A\partial_A=-\frac{\beta}{F}(\partial_x+v\partial_T),\qquad
\boxed{h_x+v h_T=0\quad\text{at }x_b(T)}.
$$

Here $1-v^2=F/\beta^2>0$. The condition is regular through the turn. The derivative of the observed wall amplitude is $d h_b/dt=h_T/\beta$ using this condition. A static-coordinate zero derivative $h_x=0$ would give the wrong moving reflection law.

For comparison, $\Psi=r^{3/2}h$ satisfies

$$
\Psi_{TT}-\Psi_{xx}+F\left[\frac{L}{r^2}+\frac{3F'}{2r}+\frac{3F}{4r^2}\right]\Psi=0,\qquad
(\partial_x+v\partial_T)\Psi=\frac{3F}{2a}\Psi
$$

with the second equation evaluated at the wall. Here $F'=dF/dr$. The Robin term is essential when using this variable.

## Which inner region is being tested?

The [launch model](../../checkpoint_2026_12_12/drive/GEOMETRY.md) controls the donor during emission. Its [endpoint estimate](../../checkpoint_2026_12_12/coherent/ANGLES.md) places the donor radius between 4.6931 and 4.6966 at final emission and the wall radius above 4.699 at reception. These are different events. The [earlier continuation](../../checkpoint_2026_12_12/wave_capture/NUMERICS.md) prescribes the bulk mass after the pulse. A constant mass at the wall alone cannot specify the inner boundary for tensor waves.

Extending the vacuum annulus to a black-hole horizon with no radiation supplied from a past horizon is an **additional choice of post-pulse data and geometry**. Finite static-time propagation on $x\in(-\infty,x_b]$ requires initial wave data. No reflected signal from $x=-\infty$ is needed. Scattering within the vacuum region is allowed. If a donor remains between the wall and the horizon, this full vacuum continuation need not apply.

### Transmission at a remaining pressureless donor

Consider instead the [dust continuation](DUST.md). Here $R(s)$ denotes the donor radius, $s$ its proper time and $m$ its constant mass parameter in the launch normalization. Use $F_i=1+r^2$ inside and $F_o=F$ outside, $T_i$ and $T_o=T$ the two static times, and $dx_j/dr=1/F_j$ for $j=i,o$. Set $\beta_i=\sqrt{F_i(R)+R'^2}$, where $R'=dR/ds$. The launch relation $\mu=4m(\beta_i-m/R^2)$ gives

$$
\beta_o=\beta_i-2m/R^2,\qquad \beta_o^2=F_o(R)+R'^2 .
$$

Use the positive roots on the static branches. The chosen normal points to **increasing** $r$ on both sides of the donor. The angular jump of the background extrinsic curvature is $(\beta_o-\beta_i)/R=-2m/R^3$. This is the dust Israel law $-\kappa_5^2\rho_d/3$ with surface density $\rho_d=6m/(\kappa_5^2R^3)$. Conservation gives constant $m$ and the temporal jump follows by differentiating the $\beta$ relation wherever $R'\ne0$, with continuous extension at isolated turning points.

For a dust layer the TT variation of its mixed surface stress vanishes, since the volume variation again vanishes. The induced metric and jump condition then require $[h]=0$ and $[n_d h]=0$, with the bracket denoting outside minus inside. Continuity of the proper time derivative follows from continuity of $h$ along the world tube. In the donor frame let $u_d$ be its unit velocity. The two common derivatives are

$$
D=u_d h=\frac{\beta_j h_{T_j}+R'h_{x_j}}{F_j},\qquad
B=n_d h=\frac{R'h_{T_j}+\beta_j h_{x_j}}{F_j},\qquad j=i,o .
$$

Inverting gives $h_{T_j}=\beta_j D-R'B$ and $h_{x_j}=\beta_j B-R'D$. In general neither coordinate derivative is continuous. The rescaled field is continuous but $[n_d\Psi]=3[\beta]\Psi/(2R)$.

For the reduced wave stress

$$
\mathcal T_{AB}=r^3\left(D_Ah D_Bh-\tfrac12g_{AB}[(Dh)^2+Lh^2/r^2]\right)
$$

on each base, the normal flux against $X=\alpha u_d+\xi n_d$ at the interface is

$$
\mathcal T(n_d,X)=R^3\left[\alpha BD+\tfrac{\xi}{2}\left(B^2+D^2-Lh^2/R^2\right)\right] .
$$

Here $(Dh)^2$ in the stress denotes the base metric contraction. If $\alpha,\xi$ agree across the donor, the two fluxes cancel with opposite domain normals when integrated in the common proper time. Using the two static Killing fields separately gives $\alpha=\beta_j$, $\xi=-R'$ and leaves a jump $-2mR BD$ without a definite sign. This difference makes matching the multiplier important. At a regular center the local powers for $h$ are $\ell$ and $-\ell-2$ from the radial equation. A smooth solution uses the first branch and has zero limiting radial energy flux there.

The [checker](check_junction.py) tests the Casimir arithmetic, background junction signs, moving derivative, rescaled boundary and potential, donor matching and flux. It also forms the five-dimensional Ricci variation directly for a homogeneous $\ell=2$ tensor in Hopf coordinates, evaluating at the equator after differentiation. The general harmonic argument above is analytic. See the [literature comparison](SOURCES.md) for context.
