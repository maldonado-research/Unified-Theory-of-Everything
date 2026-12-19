# From a radial cloud to an expansion history

The [earlier calculation](../../checkpoint_2026_12_18/medium/SCALAR.md) found that a wave can compress a layer and that the pressure then depends on the material. Here we calculate the gravitational signal of that **difference**, through the moving dust and out to the receiver. We use the scalar-type gravitational perturbation that couples to expansion.

## Exactly what changes

Write $\epsilon$ for the marker variation, $M$ for the spherical cloud mass parameter and $\sigma$ for the derivative of angular pressure with respect to energy at fixed layer spacing. Compare two runs with slopes $\sigma_1,\sigma_0$. Keep the incident wave, gravity and matter data on the initial slice, total mass profile, emission event, dust prescription, receiver and clocks the same within each pair. The target is
$$
 Y(t)=\frac{1}{\theta_*}\left.\partial_M\partial_\epsilon
 [\theta_{\sigma_1}(t)-\theta_{\sigma_0}(t)]\right|_{0,0},
 \qquad \theta_*=3.6104628921\times10^{-5}.
$$
Here $\theta$ denotes the harmonic coefficient of the equal-proper-time expansion. The denominator is the peak linear marker response of the [unilluminated reference](../../checkpoint_2026_12_18/synchronization/PREDICTION.md). The derivative notation denotes the formal mixed coefficient. The calculation presumes an expansion at fixed angular degree on this short interval. It does not bound higher-order terms at any proposed finite mass.

We calculate the change caused by the **post-launch** compression law alone. Common contributions such as the background travel delay, scattering on the spherical metric and retuning of the falling dust subtract out. We prescribe the same initial data at $T=0$ in both runs and add no independent mixed wave. A physical source could choose different data while preparing the wave. The [constraint calculation](EDGE.md) discusses common initial data. The [field equations](EINSTEIN.md) and [map to the wall](RESPONSE.md) show why no unknown common mixed initial fields enter this difference.

## What is prescribed

Use the unit AdS length and $\kappa_5^2=1$. Set $\ell=20$, $k=\ell(\ell+2)=440$, $m=k-3$, $f=1+r^2$, $x=\arctan r$, $u=T-x$, $v=T+x$. Launch the scalar master field $\Phi_0$ with the [local material waveform](../../checkpoint_2026_12_18/budget/pulse.py) for preparation A and initial velocity $-\partial_x\Phi_0$. The data use the original common angular marker. Only the initial band $[x_L,x_F]$ can affect the first 0.0008 receiver time units. Set $d=x_F-x_L\simeq0.00016857445$, $z=(x_F-x)/d$. Place matter within this band with mass **per unit fractional depth** given by
$$
 b(z)=z^{i-1}(1-z)^{j-1}/\mathrm B(i,j),\qquad
 \rho(r)=3b(z)/(2dfr^3).
$$
Outside the band set $\rho=0$. Then $(2/3)\int r^3\rho\,dr=1$. The outer, middle and inner profiles take $(i,j)=(4,10),(7,7),(10,4)$ and peak at $z=1/4,1/2,3/4$. These analytic test densities replace the earlier source budget estimates. They serve as surrounding matter after launch. They need not be capable of generating this initial wave.

Use the [stack of perfect fluid layers](../../checkpoint_2026_12_18/medium/SCALAR.md) with no radial pressure. Put $w=r^2/(3f)$, $a=1+w$ here, $\Omega=m r^{3/2}\Phi_0$ and $J_0=1/(2rm)$. Write the physical label displacements in longitudinal gauge as
$$
 \xi=\zeta+J_0(f\Omega/r-\Omega_x),\qquad
 \eta=\psi+J_0\Omega/r^2,\qquad Z=k\psi-3\zeta/r .
$$
The harmonic coefficient $Z$ is the perturbation in the logarithm of the angular number density. Compare the following two initial states.

- **Prepared.** $\zeta,\psi$ and their time derivatives vanish. Thus $Z=\dot Z=0$ initially. This requires nontrivial displacements and velocities correlated with the wave.
- **Fixed labels.** $\xi,\eta$ and their coordinate time derivatives vanish initially. Then $Z=-3H$ for the angular metric amplitude $H$. The labels are free to move subsequently. On the initial slice use $\partial_T\partial_x\Phi_0=-\partial_x^2\Phi_0$. Coordinate rest need not coincide with rest relative to the slice normal.

Each choice gives its own comparison of pressure laws. We have no evidence that the marker or clock dynamics selects either choice.

## How the difference drives gravity

Dots here mean $\partial_T$. In the common vacuum wave the displacement equations at each radius are
$$
 \begin{aligned}
 \ddot\zeta&=(k-6)\zeta/3-B_\sigma Z+F_1,\quad
 B_\sigma=fa(r-3f\sigma/r),\\
 \ddot Z&=-2m\zeta/r+(3B_\sigma/r-kf\sigma/r^2)Z+F_2,\\
 F_1&=kf(\Omega_x-r\Omega)/(3r^3m),\qquad F_2=fk\Omega/(3r^5).
 \end{aligned}
$$
All source terms at this stage are per unit marker. With $\Delta$ denoting run 1 minus run 0, put $X=\Delta\zeta=\Delta\xi$ and $L=X+3rfa\Delta\psi$. The directly integrated difference satisfies
$$
 \begin{aligned}
 \Delta Z&=k(L-X)/(3rfa)-3X/r,\\
 \ddot X&=(k-6)X/3-B_{\sigma_1}\Delta Z+(3f^2a/r)\Delta\sigma Z_0,\\
 \ddot L&=(2mX-kL)/3 .
 \end{aligned}
$$
Here $Z_0$ is the solution for $\sigma_0$. In $\ddot L$ both direct pressure terms cancel. Starting from zero difference, this delays $L$ by two integrations relative to $X$. Computing it by subtracting full trajectories would be poorly conditioned.

The [sourced scalar master field](EINSTEIN.md) $\phi$ of the difference obeys
$$
 \phi_{TT}-\phi_{xx}+V\phi=D_x+E,\qquad
 V=(k+3/4)\csc^2 x-\tfrac14\sec^2 x ,
$$
$$
 D=-2r^{3/2}\rho L/m,\qquad
 E=\frac{2r^{3/2}\rho}m\left[(3f/(2r)-r)L+\frac{m}{3r}(L-X)\right].
$$
These formulas include the density and tilt terms required by the constraints. Retaining only the local pressure perturbation would violate stress conservation. Solve with zero difference data. Take the signed trace on the vacuum segment $v=V_i(0)$ inside the falling dust. The [receiver equations](RESPONSE.md) propagate it with zero initial difference in the wall and dust states. No reflection from the receiver returns to the dust within this interval.

## Numerical method

[The main calculation](coupling.py) advances along $dx/dT=\pm1$. For the common wave advance both $\Phi_{0,T}\pm\Phi_{0,x}$ with source $-V\Phi_0$. For the difference use
$$
 (\partial_T+\partial_x)\phi=P-D,\qquad
 (\partial_T-\partial_x)P=D_T+E-V\phi .
$$
This avoids any numerical radial derivative of the matter. On rows $T=jh$, $h=d/n$, store all outgoing labels $u=-x_F+ih$. Right-moving updates use the same index. Left-moving updates start two indices earlier or on the quiet front, with a half step at index one. The material stays at fixed background radius and uses implicit trapezoids, first for the reference then for the difference. The characteristic trapezoids use the new and old source values. Interpolate along each ray to the collar and then across rays to the dust labels. Rescale the small trace to unit peak for the [dust and wall solve](response.py) and restore its amplitude afterward.

The [independent integral calculation](INVERSE.md) replaces this characteristic march by a retarded integral in the core. The two methods share the initial profile and the spherical geometry.

## Results and limits

Compare $\sigma_1=1$ with $\sigma_0=0$. The [sampled data](response.csv) have 800 intervals across the launch band and 320 in receiver time. Each column ending in `_trace` records $\phi$ at the collar. The corresponding `_expansion` records $Y$. The largest absolute values of $Y$ occur at the final sample for these six curves.

| Mass profile | Fixed labels | Prepared | Fixed peak / prepared peak |
|---|---:|---:|---:|
| Outer | $4.805\times10^{-11}$ | $5.551\times10^{-21}$ | $8.66\times10^9$ |
| Middle | $4.725\times10^{-11}$ | $2.918\times10^{-21}$ | $1.62\times10^{10}$ |
| Inner | $1.486\times10^{-11}$ | $6.202\times10^{-22}$ | $2.40\times10^{10}$ |

These are coefficients **per unit model mass**. The large ratios compare two very small responses. No detector sensitivity or observed signal is implied. For the middle profile, doubling both grids from 800 and 320 to 1600 and 640 changes the two expansion histories by less than 0.01% of their respective refined peaks. The changes fall approximately fourfold at each doubling from 200 and 80. These are convergence tests, without certified continuum error bounds.

The model has an [instability at high angular degree](RELATED.md) and even the [finite thickness alternative](EDGE.md) needs a separate stability analysis. Restricting the linear calculation to one degree over a short interval does not cure a material instability. This result does not correct the earlier expansion residual for all effects of the source mass.

[Recalculate the CSV](measure.py) · [Check all traces](check_measure.py) · [Refine the grids](check_refine.py) · [What can be inferred?](DESIGN.md)
