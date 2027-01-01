# Does the signal survive to infinity?

**Yes for this linear response.** Scattering by the Schwarzschild exterior changes later terms, but cannot cancel the leading edge. Here we prove that statement at fixed retarded time as radius tends to infinity. This limit is often called future null infinity. It is distinct from waiting arbitrarily long at a fixed detector.

## Radiation coefficient

Use [the axial variables](AXIAL.md), $\lambda=4$, and [the preparation](FRONT.md) with optical envelope coefficient $c_*$. Define
$$
 u=t-z+z_*,\qquad w=t+z-z_*,\qquad
 U_\infty=N_\infty u,\qquad
 A=-\frac{c_*r_*N_*^2}{8}\int b(v)\,d\mu_{r_*}.
$$
Here $N_\infty$ is the lapse at spatial infinity and $U_\infty$ is the usual retarded time measured using the clock at infinity, translated to start at the first arrival. Suppress the fixed angular tensor $X_{\hat a\hat b}$. With $\mathcal E$ the linearized angular tidal coefficient, the result is
$$
 \boxed{\displaystyle
 \lim_{r\to\infty} r\,\mathcal E\big|_{U_\infty}
    =\frac{A}{N_\infty^{p+2}}U_\infty^p+O(U_\infty^{p+1}) .}                 \tag{1}
$$
For two populations, subtract their coefficients. A nonzero difference gives different radiation for sufficiently small positive retarded time. The comparison fixes identical drive, geometry, angular axes and retarded-time origin.

## Passage through the vacuum

Choose a finite $w_0>0$ so that the incoming segment $w=w_0$, $0\le u\le u_0$ lies strictly in vacuum. It intersects the first ray at a fixed finite radius. In vacuum $Z=r\psi$, $\lambda h_t=-Z'$, $\lambda h_z=-\partial_t Z$ and
$$
 4\psi_{uw}=-V\psi,\qquad V=N_\infty^2 F(6/r^2-6M/r^3),\quad
 F=1-2M/r,\quad dr/dz=N_\infty F .
$$
The curvature equation becomes
$$
 r\,\mathcal E=\frac{-\partial_t\partial_z\psi+
        (N'/N-r'/r)\partial_t\psi}{\lambda N^2}.                         \tag{2}
$$
Moreover $\partial_t\psi=\lambda(R-S)/2$ with $R,S$ defined by (4) of [AXIAL.md](AXIAL.md). Their time derivatives give $\partial_t^2\psi=\lambda A u^p+O(u^{p+1})$ on the segment. At each fixed radius integrate from the front, obtaining $\psi=O(u^{p+2})$. The incoming null derivative $2\psi_w$ follows by integrating the wave equation in $u$ from zero, giving $O(u^{p+3})$, also for its $w$ derivative since $V'$ is bounded there. Thus $g(u)=\psi(u,w_0)$ has
$$
 g(0)=g'(0)=0,\qquad g''(u)=\lambda A u^p+O(u^{p+1}).
$$
These are derivatives along the segment. This step avoids assuming uniformity in radius of the previous finite-distance asymptotic.

Now $r$ at $(u,w)$ is determined by $z=z_*+(w-u)/2$. With $r_0(u)=r(u,w_0)$,
$$
 B(u)=\frac14\int_{w_0}^\infty V\,dw
 =\frac{N_\infty}{2}\left(\frac{6}{r_0(u)}-\frac{3M}{r_0(u)^2}\right).
$$
Both $B$ and the corresponding integral with $|\partial_u V|$ are bounded for small $u$. The characteristic equation is
$$
 \psi(u,w)=g(u)-\frac14\int_0^u\int_{w_0}^w V\psi\,d\tilde w\,d\tilde u .
$$
Iteration or Grönwall gives $\sup_w|\psi(u,w)|=O(u^{p+2})$. Differentiating first once and then again gives uniform bounds $\psi_u-g'=O(u^{p+2})$, $\psi_{uu}-g''=O(u^{p+1})$. All three have limits as $w\to\infty$ by absolute convergence. Meanwhile $\psi_w,\psi_{ww}$ tend to zero by their integrals from the front and the decay of $V,V'$. Use $-\partial_t\partial_z=\partial_u^2-\partial_w^2$ in (2). The first derivatives have bounded limits and their coefficient vanishes, proving (1).

In particular for $g(u)=u^{p+2}$ the limiting field has
$$
 \psi(u,\infty)=u^{p+2}\left[1-B(0)u/(p+3)+O(u^2)\right].
$$
This correction concerns a pure-power boundary trace. For the actual cloud the uncomputed next term of $g$ also contributes. [A characteristic integration](check_vacuum.py) tests the vacuum law independently using finite observation ranges and an integrable radial tail.

## What would one measure?

In the radiation zone use the outgoing strain convention $h^{\rm TT}_{\hat a\hat b}\sim H(U_\infty)X_{\hat a\hat b}/r$, with $H,H'$ zero before arrival. The leading relation $\lim r\mathcal E=-H''/2$ follows from the transverse curvature in an asymptotically inertial wave frame. Hence the leading strain coefficient is
$$
 H=-\frac{2 A\,U_\infty^{p+2}}
          {N_\infty^{p+2}(p+1)(p+2)}+O(U_\infty^{p+3}).
$$
Curvature carries power $p$, the strain carries power $p+2$. A strain detector does not read the curvature coefficient directly. The result is for the linearized outgoing field. A full nonlinear waveform, late-time stability, an astrophysical preparation and practical sensitivity remain open. In exact spherical symmetry the vacuum mass fixes the exterior by Birkhoff's theorem. Here the angular redistribution has quadrupole symmetry and the initial perturbation is in the matter.

For [the geometric preparation](GEOMETRIC.md), take the **difference** throughout this proof, replacing $A$ by $-c r_* N_*^2\Delta I_*/32$. The estimates for the difference of the time derivatives of $R,S$ are precisely the required boundary data. The individual geometric pulses can begin at a lower power.
