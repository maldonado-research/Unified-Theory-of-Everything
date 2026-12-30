# A local tidal test in four spacetime dimensions

A cloud can be probed **inside the matter** by specifying an initial rate of deformation of space. The first proper-time derivative of the tidal tensor then contains the fourth momentum moment. We give one family of constraint-satisfying initial data and a pointwise inversion for three fourth moments. The result holds at the initial instant with gravitational feedback, even at finite perturbation amplitude under the positivity condition below.

The experiment specifies data on a slice, with ideal stations and full tidal tensors. It does not show that a distant transmitter can create these data, that a returning wave transports the same information to vacuum, or that matter is stable at later times.

## Conventions and kinetic moments

Use mass one, $8\pi G=1$, signature $(-+++)$, $G_{ab}+\Lambda g_{ab}=T_{ab}$ and $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots$. Begin with a regular static Einstein–Vlasov solution on the region of interest,
$$
 ds^2=-N^2 dt^2+dr^2/F+r^2d\Omega_2^2,\qquad N,F>0 .
$$
Let $\gamma$ be its spatial metric. At a given point write $p=(p_r,p_\theta,p_\phi)$ for **orthonormal** spatial momentum components, $p_\perp^2=p_\theta^2+p_\phi^2$, $W=\sqrt{1+|p|^2}$. Use the time-even equilibrium distribution $f=f(NW,r^2p_\perp^2)$ with $\rho=\int f W\,d^3p$, $S_{ij}=\int f p_i p_j\,d^3p/W$. Define
$$
 M_{ijab}=\int f\frac{p_i p_j p_a p_b}{W^3}\,d^3p,\qquad
 (A,B,C)=\int\frac{f}{W^3}\,(p_r^4,p_r^2p_\perp^2,p_\perp^4)\,d^3p.
$$
Thus $M$ is a fourth velocity moment weighted by local particle energy. We use sufficiently regular data with convergent differentiated moments and a classical local evolution. For a distribution on a prescribed geometry the kinetic differentiation below is still meaningful, but the gravitational readout requires Einstein's equations.

## A finite perturbation satisfying both constraints

Use the future normal $n$, and extrinsic curvature $K=-\tfrac12\mathcal L_n\gamma$. Choose a smooth symmetric tensor $k$ compactly supported where $\rho$ is bounded below by a positive constant, with
$$
 D^i k_{ij}=D_j\vartheta,\qquad \vartheta=\operatorname{tr}_\gamma k .
$$
Here $D$ is the spatial covariant derivative. On the initial slice keep $\gamma$ and set
$$
 K=\varepsilon k,\qquad f_{\rm init}=\lambda f,\qquad
 \lambda=1+\varepsilon^2\frac{\vartheta^2-k:k}{2\rho}
$$
with $\lambda=1$ off the support. Take $\varepsilon\ne0$ small enough that $\lambda>0$. Spatial momentum density remains zero by reversal, so the displayed condition on $k$ gives the momentum constraint. The Hamiltonian constraint is
$$
 {}^{(3)}R+(\operatorname{tr}K)^2-K:K=2(\lambda\rho+\Lambda).
$$
It holds exactly since the static slice had $K=0$. The change in particle number density is allowed at second order. At linear order only the extrinsic curvature is changed. Two equilibria with the same metric and stress receive the same $k$ and $\lambda$.

## Why the tidal derivative measures the fourth moment

Fire freely falling stations along the initial normals, using Gaussian proper time $\tau$ near the slice. Use a parallel orthonormal triad at each station, initially aligned with a spatial frame. Intermediate dots below refer to **coordinate components** differentiated at $\tau=0$ in Gaussian coordinates, evaluated in an initially orthonormal basis. Use covariant spatial momenta $P_i$ as canonical coordinates. Then
$$
 W=\sqrt{1+\gamma^{ab}P_aP_b},\qquad
 S^{\rm init}_{ij}=\frac1{\sqrt{\det\gamma}}
 \int f_{\rm init}\frac{P_iP_j}{W}\,d^3P.
$$
The Hamiltonian in this slicing is $W$. The Vlasov equation gives $\dot f=-\{f_{\rm init},W\}$, odd in $P$ because both bracket entries are even. Consequently no time derivative of the distribution contributes to the initial density and spatial stress derivatives. This holds also for position-dependent $\lambda$. Differentiating the other factors at fixed $P$ gives $\dot W=\varepsilon k^{ab}P_aP_b/W$ and
$$
 \dot\rho_{\rm init}=\varepsilon\lambda(\vartheta\rho+S:k),\qquad
 \dot S^{\rm init}_{ij}=\varepsilon\lambda[\vartheta S_{ij}-(M:k)_{ij}],\qquad
 (M:k)_{ij}=M_{ijab}k^{ab}.
$$
Here $\rho,S,M$ on the right are those of the original equilibrium.

The tidal tensor $\mathcal E_{ij}=R_{i n j n}$ gives the negative of relative acceleration per unit separation. The Gauss relation and the spatial Einstein equation give
$$
 \mathcal E_{ij}={}^{(3)}R_{ij}+(\operatorname{tr}K)K_{ij}
 -K_i{}^aK_{aj}-{}^{(4)}R_{ij},\qquad
 {}^{(4)}R_{ij}=S^{\rm init}_{ij}
 +\left[\Lambda+\frac{\rho_{\rm init}-\gamma^{ab}S^{\rm init}_{ab}}2\right]\gamma_{ij}.
$$
On the initial slice both $\mathcal E$ and $\dot K_{ij}=\mathcal E_{ij}-K_i{}^aK_{aj}$ are known from the initial geometry and the lower moments. The time derivative of the intrinsic Ricci tensor follows from $\dot\gamma=-2K$ and its spatial derivatives. To convert $\dot{\mathcal E}_{ij}$ to the parallel frame add $K_i{}^a\mathcal E_{aj}+K_j{}^a\mathcal E_{ia}$ at the event.

Thus **only** the term $-\varepsilon\lambda M:k$ in the coordinate stress derivative is unknown if the static metric, lower moments and initial deformation are calibrated. Compute the parallel-frame tidal derivative $J_{\rm known}$ by differentiating the two displayed curvature equations with that term omitted, keeping all metric and volume derivatives. For measured $J=\partial_\tau\mathcal E$ in the parallel frame,
$$
 U=\frac{J-J_{\rm known}}{\varepsilon\lambda}
 =M:k-\tfrac12\operatorname{tr}(M:k)\, I_3 .
$$
Equivalently for a matched pair one may use $\Delta J/(\varepsilon\lambda)$ and replace $M$ by $\Delta M$. This avoids calculating $J_{\rm known}$. The tensor readout is operationally fixed by the initial slice, station worldlines and triads. Coordinate gauge choices do not enter their Riemann measurements.

## A compact axial pattern and a spherical one

Let $ds=dr/\sqrt F$ denote spatial proper radius in this section, and use angular indices $a,b$ on the unit sphere with derivative $\nabla$. For the axial quadrupole take
$$
 X_\theta=0,\quad X_\phi=\sin^2\theta\cos\theta,\quad
 X_{ab}=\nabla_{(a}X_{b)},\quad X_{\theta\phi}=-\tfrac12\sin^3\theta .
$$
This smooth, divergence-free vector harmonic has $\nabla^a X_{ab}=-2X_b$. The initial tensor in coordinate components is
$$
 k_{ss}=0,\quad k_{sa}=L X_a,\quad
 k_{ab}=H X_{ab},\qquad
 H=\frac{r^2}2\left(\frac{dL}{ds}+2\frac{dr}{ds}\frac Lr\right).
$$
Its trace and radial divergence vanish, and the angular divergence is $(dL/ds+2L\sqrt F/r-2H/r^2)X_a=0$. Using both the mixed and angular components is essential to the constraint. There is no independent purely angular transverse traceless harmonic assumed here.

For a spherical addition in the orthonormal frame choose
$$
 k_{\rm sph}=\operatorname{diag}(a,b,b),\qquad a=b+r\,db/dr.
$$
Indeed the radial momentum constraint reduces to $(a-b)(dr/ds)/r=db/ds$. Superpose these two patterns before calculating the quadratic density correction.

Tangential rotation symmetry gives $M_{rrab}=B\delta_{ab}/2$ and $M_{abcd}=C(\delta_{ab}\delta_{cd}+\delta_{ac}\delta_{bd}+\delta_{ad}\delta_{bc})/8$ in orthonormal components. For the axial part alone the mixed output is $U_{ra}=B k_{ra}$, and the trace-free angular output is $U_{ab}=C k_{ab}/4$. The spherical addition contributes
$$
 U_{rr}=\tfrac12[(A-B)a+(B-C)b],\qquad
 U_{\theta\theta}=U_{\phi\phi}=-\tfrac12(Aa+Bb).
$$

## One preparation on a radial band

In the chosen length units set $L=r\chi$ and $b=\chi$ with a smooth cutoff $\chi$ equal to one on the desired band and supported inside positive density. Absorb the inverse-time scale in $\varepsilon$. Along $\theta=\pi/4$ in the band the combined orthonormal $k$ has unit diagonal, $k_{r\phi}=1/2$, $k_{\theta\phi}=-3\sqrt F/8$, $k_{r\theta}=0$. The inversion is
$$
 \boxed{B=2 U_{r\phi},\qquad C=-\frac{32 U_{\theta\phi}}{3\sqrt F},
 \qquad A=-2 U_{\theta\theta}-B.}
$$
The redundant radial component checks $2 U_{rr}=A-C$. One initial deformation therefore suffices given simultaneous **local** readouts throughout the band. Dividing by $\varepsilon\lambda$ and estimating a time derivative can magnify measurement error. If each calibrated entry of $U$ has error at most $\eta$ and $F$ is exact, the respective errors in $B,C,A$ are bounded by $2\eta,32\eta/(3\sqrt F),4\eta$.

[Exact algebra checks](check_axial.py) verify the constraints on an arbitrary regular spatial profile, angular averages, curvature trace reversal, frame conversion and inversion. The argument is restricted to the initial instant. It makes no claim about a vacuum echo or a finite-time detector estimate.
