# Which scalar equations apply to a moving closed brane?

The vacuum between the shells has a nonzero Schwarzschild mass. Kodama, Ishibashi and Seto give the moving brane junctions. Kodama and Ishibashi give the vacuum gravitational wave equation and metric reconstruction with the mass retained. The zero-mass limit provides a separate check on the signs and units of the density boundary condition.

## Translating the junctions

[Kodama, Ishibashi and Seto (KIS)](https://arxiv.org/pdf/hep-th/0004160v3), pp. 7–8 and 11–12, Eqs. (69)–(71) and (111)–(124), use the same inward normal as [our junction calculation](JUNCTION.md) and define extrinsic curvature with the opposite sign. Take three spatial dimensions on the brane, $k^2=\lambda=\ell(\ell+2)$, $\ell\ge2$, and $S=Y$, $S_i=-\widehat D_iY/k$, $S_{ij}=Q_{ij}/k^2$. With $u$ the background wall velocity, the longitudinal gauge dictionary is
$$
(F,F_{uu},F_{u\perp},F_{\perp\perp})=(-\Psi_b,-2A_b,B,2C),\qquad
(\Phi_{\rm KIS},\Psi_{\rm KIS},Y_\perp)=(-\Psi,A,\zeta).
$$
Their Eq. (124) gives $2k^2\zeta/a^2=\kappa_5^2\pi_T$. Since $\pi_T=\sigma k^2\Pi$ and $\kappa_5^2\sigma=6$, this gives $\zeta=3a^2\Pi$. At zero material anisotropic stress $\zeta=0$. In terms of the dimensional density and pressure in KIS,
$$
(\rho+p_{\rm KIS})aV/k=-\sigma J,\qquad
\rho\Delta+(a/k)\dot\rho V=\sigma\delta e.
$$
Equations (121) and (123) now give $-\Psi_{b,n}+HB-\beta C=-\delta e$ and $B=-6J$. Keeping $\delta p$ directly in the temporal junction avoids evaluating $\dot p/\dot e$ at the turn, where $\dot e=0$.

[Mukohyama](https://arxiv.org/pdf/hep-th/0006146v2), pp. 4–6 and 12, Eqs. (24)–(25), (34)–(35) and (66), treats the embedding and the induced metric variations separately. This matters at the donor, where the two sides require a jump calculation. The receiver's reflection symmetry is essential to the one-sided formula above.

## Reconstructing the metric with nonzero mass

[Kodama and Ishibashi (KI)](https://arxiv.org/pdf/hep-th/0305147v3), pp. 4–6 and 8–10, Eqs. (2.4)–(2.15) and (3.2)–(3.17), take a two-dimensional orbit metric $g=-f\,dT^2+dr^2/f$. Set
$$
n=3,\quad K=1,\quad 2M=\mu,\quad x=\mu/r^2,\quad y=-r^2,\quad
f=1+r^2-x,\quad m=k^2-3,\quad q=m+6x .
$$
Here $q$ is KI's $H(r)$, independent of the expansion rate $H=\dot a/a$. For $\mu\ge0$ and $\ell\ge2$, $q\ge5$. Monopole and dipole modes need separate treatment. With $D$ the orbit derivative, $Q(r)$ from KI (3.7) and $f'=df/dr$, their reconstruction reads
$$
\left(\Box_2-\frac{Q(r)}{16r^2q^2}\right)\Phi_{\rm m}=0,\qquad
\widetilde\Omega=r^{3/2}q\Phi_{\rm m},
$$
$$
rF=\frac{(2q-3rf')\widetilde\Omega+6rD^arD_a\widetilde\Omega}{12r^2 q},
\qquad
r(F_{ab}+Fg_{ab})=
\frac{D_aD_b\widetilde\Omega-\tfrac12 g_{ab}\Box_2\widetilde\Omega}{q}.
$$
The vacuum constraints $F^a{}_a=-2F$ and $D_b[r(F^b{}_a-2F\delta^b_a)]=0$ give the trace-free and mixed equations in [the junction calculation](JUNCTION.md).

**A normalization test.** KIS restrict their scalar master reduction to a constant-curvature orbit space. For $\mu=0$, KI (3.17) gives $\Omega_{\rm KIS}=r^{3/2}\Phi_{\rm m}=\widetilde\Omega/m$. For $\pi_T=0$, KIS (161) on p. 16 gives
$$
a D_\perp(\Omega_{\rm KIS}/r)=-\kappa_5^2 a^3\rho\Delta/m.
$$
Using $\dot\rho=-3H(\rho+p_{\rm KIS})$ recovers $\beta\widetilde\Omega-D_\perp\widetilde\Omega=6a^3(\delta e-3HJ)$. The [mass-dependent calculation](check_master.py) checks the same boundary combination directly from KI. The bulk wave operator still depends on $\mu$.

## Which stability tests transfer?

- **Gravitational data.** [Langlois et al.](https://arxiv.org/pdf/hep-th/0012044v1), p. 8, Eqs. (5.4)–(5.5), retain projected Weyl anisotropic stress even when material stress is isotropic. [Cardoso et al.](https://arxiv.org/pdf/0705.1685v1), pp. 4–6, Eqs. (18), (28) and (33a), couple brane density to a bulk solution for a flat brane in pure AdS. [Deffayet](https://arxiv.org/pdf/hep-th/0409302v2), pp. 8–12, Eqs. (11)–(21), illustrates the role of compatible data and the coefficient of the incoming characteristic. A regular junction matrix alone provides no global evolution estimate.
- **Boundary motion.** Even a fixed induced metric can produce a frequency-dependent scalar boundary condition [as Andrade et al. show](https://arxiv.org/pdf/1504.07580v1), p. 10, Eqs. (2.42)–(2.44). For an oscillating shell in four spacetime dimensions, [Hu, Lan and Guo](https://arxiv.org/pdf/2610.03798v1), pp. 6–8, Eqs. (3.4a,b) and (3.17)–(3.19), retain velocity and displacement derivatives. Simply evaluating static junctions at a moving radius would miss such terms.
- **Bounce comparisons.** [Kravchenko](https://arxiv.org/pdf/2511.18522v5), p. 43, Eqs. (95)–(98), illustrates a four-dimensional closed bounce with a curvature variable regular for nonzero field velocity. [Sherpa et al.](https://arxiv.org/pdf/2608.22855v1), pp. 8–9, Eq. (24), study a charged AdS shell with a test mode obeying $v_k''+(k^2-a''/a)v_k=0$. [Maier, Pace and Soares](https://arxiv.org/pdf/1310.5038v1), pp. 1 and 7, Eq. (62), use a timelike extra dimension and consider a closure with vanishing Weyl and radiation anisotropic stresses. [Deng et al.](https://arxiv.org/pdf/2508.20937v1), pp. 4 and 7, Eqs. (2.4) and (2.20)–(2.24), use a static thick brane with a bulk scalar. Each changes an ingredient of the coupled problem.
- **Shell instabilities.** [Yang, Bonga and Pan](https://arxiv.org/pdf/2207.13754v2), p. 4, Eq. (19), find a short-wavelength warping instability for same-sign surface pressure and density. [Pitre, Schneider and Poisson](https://arxiv.org/pdf/2604.05980v1), pp. 2 and 23, Eq. (1.2) and Fig. 7, also find growing low multipoles for a static barotropic shell in four spacetime dimensions. Here the receiver's total pressure includes tension, $\sigma(p-1)$. Its dimension, motion and reflection condition require a fresh mode analysis.

## Search scope

On 15 December 2026 (UTC), 19 targeted Firecrawl paper searches returned 228 ranked results with 169 distinct primary identifiers. Six searches used a date filter starting 1 January 2025. The [inventory](SOURCES.json) records the rankings and hashes of 34 versioned PDFs, including six from the preceding tensor study. Page numbers count PDF pages. We checked selected equations and passages. Distinct identifiers can represent related versions of a work. This search cannot establish priority.
