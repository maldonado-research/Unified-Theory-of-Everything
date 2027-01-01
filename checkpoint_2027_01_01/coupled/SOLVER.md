# Coupled evolution in an outgoing strip

[evolve.py](evolve.py) solves for the metric and [stream.cpp](stream.cpp) integrates the particle response to that metric. The output is an integral of tidal shear in vacuum. The predicted velocity moment enters only in subsequent comparisons. We work at first order in the amplitude of the disturbance, allowing repeated gravitational feedback at that same order.

## Geometry and launch

Use the two [static spheres](../../checkpoint_2026_12_30/phase/SPHERE.md) with distributions $f_0$ and $f_1=f_0+\delta f/8$, unit particle mass, $8\pi G=c=1$ and central lapse one. Both have the same background
$$
 ds^2=X(-dt^2+dz^2)+r^2d\Omega^2,\qquad X=N^2.
$$
Place the launch edge at $z=0$ with $X(0)=x$, $r(0)=r_*$. The sphere solution supplies $r_*,m(0)$ at this lapse. With $F=1-2m/r$, integrate
$$
 r'=\sqrt{XF},\qquad n=\frac{N'}N=\frac{r'}{F}\left(\frac{m}{r^2}+\frac{rP}{2}\right),
 \qquad X'=2Xn,\qquad m'=r^2r'\rho/2 .
$$
Use $P=(2-X)^4/(11X^2)$ and $\rho=3P+8(2-X)^3/(11X)$ up to the surface $X(z_s)=2$, then zero. DOP853 uses relative and absolute tolerances $3\times10^{-13}$ and $10^{-15}$ with inward and outward step caps 0.008 and 0.012. Metric evolution uses dense output. Orbit integration uses four-point cubic interpolation of $r,X,r',n$ on a uniform optical grid of spacing **dz**.

For the [odd quadrupole](../front/AXIAL.md), $h_t,h_z$ are the axial metric coefficients, $U$ is angular stress and $L_z$ is radial current in the axial equations. Evolve the undifferentiated fields
$$
 Y=(R,S,Z),\quad R=(h_t-h_z)/r,\quad S=(h_t+h_z)/r,\quad
 Z=\frac{r^4}{X}\left[\partial_t(h_z/r^2)-\partial_z(h_t/r^2)\right].
$$
Use the [geometric preparation](../front/GEOMETRIC.md) with $L=(-z)_+^3$ on the sampled initial interval and zero initial kinetic change $g$. The grid moves with the outgoing ray, covering $0\le d=t-z\le D$. The three metric characteristics have speeds $0,2,1$ in $d$. A particle has speed $1-v>0$ there. Backward paths thus close on the initial interval or on the zero front at $d=0$. The inner taper and center are outside this domain of dependence.

Divide all linear fields by $D^2$ during the calculation. Define $C(u)=[r'(-u)u-3r(-u)/2](u/D)^2$ and $b=(d-t)_+$. The initial data propagated along each characteristic without sources give
$$
 Y_{\rm free}=(C(d),\,C((d-2t)_+),\,-2r(-b)^2 b^3/D^2).
$$
Write $\mathcal M(Y,(U,L_z))$ for the three integrals of
$$
 \left(-XU/r-XZ/r^3+\kappa S,\quad -XU/r+XZ/r^3-\kappa R,\quad
 2r^2 L_z+2r(R-S)\right),\qquad \kappa=r'/r ,
$$
each along its own past characteristic with positive lag measure.

## Particle kernels

For a distribution $f$, $K_fY=(U,L_z)$ uses the **undifferentiated** source and zero initial amplitudes in [angular transport](ANGLES.md). Set $\sigma=10^{-9}$ solely for numerical scaling. Assemble $K_0$ for $f_0$ and $K_\Delta$ directly for $(f_1-f_0)/\sigma$. The latter incorporates $1/(8\sigma)$ in the distribution coefficients. The [center expansion](../../checkpoint_2026_12_30/phase/check_replay.py) through order 64 supplies a degree 23 Chebyshev fit to the radius profile ratio $y(X)/X$ as a function of $1.2-X$. The Abel construction gives a polynomial times $(1.2-q)^{11/2-l}$ for each $J^l$ coefficient after removing the common factor $\sqrt q$, $l=0,1,2$. Coefficient preparation uses 66 decimal digits before conversion to double precision. The code differentiates these polynomials with their prefactors for $f_E,f_J$.

At a receiving point with $X<Q$, take $Q=2$ for the reference or $1.2$ for the signed difference. Set
$$
 q=E^2=X+(Q-X)e,\quad p^2=q/X-1,\quad W=E/N,\quad
 v=p\mu/W,\quad J=r^2p^2(1-\mu^2).
$$
The energy rule uses **ne** Gauss–Jacobi nodes on $[0,1]$ with weight $e^{1/2}(1-e)^\beta$, absorbing $(Q-q)^\beta$ from the distribution derivatives. Here $\beta=1/2$ or $5/2$, respectively. After azimuthal integration the remaining measure factor is $\pi(Q-X)^{\beta+3/2}/(XN)$. Use **nm** Gauss–Legendre nodes for $\mu\in[-1,1]$. The kernel vanishes for $X\ge Q$.

At fixed $q,J$ integrate from the receiver backward in coordinate lag $s$ with $\chi(0)=0$,
$$
 \frac{dz}{ds}=-v,\qquad \frac{dv}{ds}=\frac{X}{q}\left[n-(\kappa-n)J/r^2\right],
 \qquad \frac{d\chi}{ds}=\frac{\sqrt J X}{Er^2}.
$$
Use **steps** equal RK4 steps over $\min(t,d/(1-\sqrt{1-1/Q}))$ with cubic Hermite interpolation. This upper bound uses $X\ge1$. Stop integration of the source at the front $d_0=t-s-z(s)=0$ or initial slice, splitting also at $d_0=2(t-s)$ if crossed to resolve the incoming pulse. Crossings use up to five clipped Newton updates. Apply **nl** Gauss–Legendre nodes per segment.

At each node rotate the source pair $(s_b,s_a)$ by $M_2(\chi)$ of [ANGLES.md](ANGLES.md), then project its second component with $J^2/(4W)$ for $U$ and its first with $NvJ/2$ for $L_z$. Source factors use the past position, projection factors use the receiver. Evaluate $Y_{\rm free}$ directly along the path to preserve its cutoffs. The remaining field enters through interpolation. Summing the weighted projections gives a direct vector for the free data and sparse two-by-three blocks for the correction.

## Discretization and iteration

The delay grid has **res** equal intervals. Time steps begin at $D/\mathrm{res}$ through $4D$, then grow by a factor $1+1.6/\mathrm{res}$ up to nominal size $0.64/\mathrm{res}$, adjusting steps to hit $z_s$ and both readout times. Local Lagrange interpolation uses **order** $k=4,6,8$ points per coordinate, shifting stencils at boundaries. The outgoing integral at fixed $d$ accumulates $k/2$ Gauss points per time cell, exact for its interpolating polynomial. Incoming and vertical integrals each use $k$ Gauss points over the whole lag interval of length $\min(t,d/2)$ or $\min(t,d)$ with tensor interpolation. These integrals can cross interpolation cells. Stencils can sample later grid times, so the iteration covers the entire grid.

Write $Y_\Delta=(Y_1-Y_0)/\sigma$. Solve
$$
 \begin{aligned}
 Y_0 &= Y_{\rm free}+\mathcal M(Y_0,K_0Y_0),\\
 Y_\Delta &= \mathcal M(Y_\Delta,K_\Delta Y_0+K_0Y_\Delta+\sigma K_\Delta Y_\Delta).
 \end{aligned}
$$
The final term retains the finite equilibrium difference. For comparison solve $Y_F=Y_{\rm free}+\mathcal M(Y_F,0)$ with frozen currents, then $Y_A=\mathcal M(Y_A,K_\Delta Y_F)$ for one material response. [Feedback](FEEDBACK.md) explains the separate orders. Each iteration starts with zero correction to the prescribed free data. Stop when the maximum absolute update divided by the larger of $10^{-100}$ and the new correction's maximum absolute entry falls below $3\times10^{-13}$. Fail after 60 iterations. Report the largest iteration count and largest final relative update across the reference, single and full contrast solves. This stopping rule measures iteration agreement only.

## Exterior readout and constraint

At $z_o=z_s+0.25$ and $z_s+1.25$, sample at $t=z_o+D$. The [vacuum identity](TWO_STATIONS.md) restores the cubic launch normalization and gives
$$
 \mathrm{full}=-\frac{128 r_o X_o}{r_* x D^4}\int_0^D\Delta\mathcal E(u,z_o)\,du
 =-\frac{64\sigma}{r_*xD^2}
 \left[R+S+\frac{nZ}{2r}\right]_{Y_\Delta,o}.
$$
Use $Y_A$ for **first** and subtract first from full for **feedback**. **Common** and **frozen** use $Y_0$ and $Y_F$ without $\sigma$.

At fixed $t$, $\partial_z=-\partial_d$, so the vacuum constraint requires $\partial_dZ=2r(R+S)$. A one-sided derivative on the final $k$ delay nodes gives the signed defect divided by $2r(R+S)$ separately for $Y_\Delta$ and $Y_0$. This diagnostic can be ill-conditioned near a zero of the denominator. It checks the exterior samples only. The computation addresses early linear propagation from an internal disturbance. Nonlinear stability, full-domain constraint control and experimental detectability remain open.
