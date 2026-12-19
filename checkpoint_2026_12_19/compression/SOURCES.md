# Independent checks on the scalar source

The [direct Einstein calculation](EINSTEIN.md) can be compared with a published equation including matter and checked against the work of the stress on an arbitrary vacuum test field. The latter check keeps the boundary terms. This matters on an interval that ends while the matter is still moving.

## Source normalization

[Kodama and Ishibashi](https://arxiv.org/pdf/hep-th/0308128v4), PDF pp. 15–16, 19, 21–24 and 39, Eqs. (5.1)–(5.6), (5.26), (5.30), (5.37)–(5.44), (5.51), (C.2) and (C.3), treat scalar perturbations with external sources. Take $n=3$, $K=1$, vanishing mass, charge, currents and electromagnetic perturbation, $\lambda=-1$. In their polynomial notation $x=z=0$ and $y=-r^2$. In what follows $x=\arctan r$ as in the [local derivation](EINSTEIN.md).

Their harmonic eigenvalue $k_{\rm KI}^2$ equals our $k=\ell(\ell+2)$. For $\ell\ge2$, $H_{\rm KI}=m=k-3$. The vector harmonic is $-\widehat D_iY/\sqrt{k}$ and the tensor harmonic is $\widehat D_i\widehat D_jY/k+\gamma_{ij}Y/3$. Thus $\tau_T=ka$ for the unprojected Hessian coefficient $a$ in our stress. The trace part is adjusted simultaneously. With $\kappa_5^2$ absorbed into the stress, use $\partial_T=-i\omega$. In their notation
$$
 \frac{S_t}{i\omega}=-rfJ,\quad \frac{S^r{}_t}{i\omega}=rS,\quad
 S_r=-rt/f,\quad S^r{}_r=r p_r,\quad S_T=2r^3a .
$$
Here $t$ on the right of $S_r$ is the radial-angular stress coefficient. The last subscript in $S_T$ denotes the tensor harmonic amplitude. The two primitives take their constants from zero difference data. There is no division by a measured frequency and no assertion about unconstrained static modes.

Equation (5.37) gives $m r^{3/2}\Phi=6r^3 H-3r^2 fU$ where $\dot U=B$. The potential is $V=f(k+3/4-r^2/4)/r^2$. In the source, $P_{S2}/m=6r^2-2k-6$ and $P_{S3}/m=-2$. Therefore, with primes denoting $\partial_r$ and $\mathcal P$ defined in the direct calculation,
$$
 \begin{aligned}
 \mathcal S&=(-\partial_T^2+\partial_x^2-V)\Phi,\\
 \frac{mr^{3/2}}{f}\mathcal S
 &=-2mr^3 a+(2k+6-6r^2)(-rfJ)+6fr(rfJ)'\\
 &\qquad +6r^2t-2r^2 S+2r^2(rS)'+2r^3p_r
 =-\frac{\mathcal P}{f}.
 \end{aligned}
$$
The overall sign switches when the second time derivative is written with a positive sign. [Mukohyama](https://arxiv.org/pdf/hep-th/0004067v2), p. 9, Eq. (54), gives a further vacuum check. For $D=5$, $\Lambda=-6$ and nonexceptional harmonics the equation for his scalar master variable agrees with the homogeneous equation for $\Omega=m r^{3/2}\Phi$.

## Stress and master field give the same pairing up to an endpoint current

Specialize to $p_r=a=0$, $t=wS$, $w=r^2/(3f)$. Define $W=fJ/r^2$ and $L_m=S+3rf W$ as in [the compact construction](SILENT.md). The preceding formula reduces to
$$
 \mathcal S=\frac{2fr^{3/2}}m\big(L_m'+rL_m/f-m W\big).
$$
For the **test** wave $\varphi$ use $\Omega_0=m r^{3/2}\varphi$ and the [vacuum metric reconstruction](../../checkpoint_2026_12_18/medium/SCALAR.md) to obtain $A,B,H$. Use a real harmonic with $\int Y^2\,d\Omega_3=1$. The local density of the pairing of half the metric perturbation with the stress, integrated over the unit sphere, is
$$
 \mathcal I=r^3(-A d+B\dot S/f+3H c).
$$
In particular $T^{Tr}=\dot S\,Y/f$ and $T^{rr}=0$. Write $R_0=r(r\Omega_0'-\Omega_0)/(3f)$. Then
$$
 \boxed{\mathcal I+\frac{km}{6f}\varphi\,\mathcal S
       =\partial_r F_r+\partial_T F_T,}
$$
$$
 \begin{aligned}
 F_r &= r^3(A-3wH)S+\frac{k}{3m}\Omega_0 L_m,\\
 F_T &= r^3 B S/f-\frac{3r^5}{f}(H\dot W-\dot H W)
       +\frac{3}{2m}(R_0\dot L_m-\dot R_0 L_m).
 \end{aligned}
$$
To derive it use $d=-S'-3S/r+kW$, $c=-r^2\ddot W/f-(wS)'-3wS/r$. Integrating derivatives of $S,W,L_m$ by parts produces $F_r$ and the first two terms of $F_T$. The remaining stress expression is
$$
 -r^3[(A'+\dot B/f-3wH')S+(kA+3r^2\ddot H/f)W].
$$
Add $-k[(\Omega_0'-r\Omega_0/f)L_m+m\Omega_0 W]/(3m)$ from the master pairing. Substituting the vacuum equation and metric gives $R_0 S-(3\ddot R_0+k R_0)L_m/(2m)$. Finally $2m S=3\ddot L_m+k L_m$ by radial conservation. This gives the last time derivative. The [algebra check](check_sources.py) differentiates the displayed currents before substitution.

For sources of compact spacetime support with zero primitives at the boundaries, the work integral over $dT\,dr$ equals $-km/6$ times the master pairing over $dT\,dx$. For the touching or moving boundaries of a finite region the current flux must be included. A second integration by parts against the wave equation gives
$$
 \varphi\mathcal S
 =\partial_x(\varphi\Phi_x-\varphi_x\Phi)
  -\partial_T(\varphi\Phi_T-\varphi_T\Phi).
$$
The compact sources and fields in [the silent family](SILENT.md) consequently have zero total pairing with **every** homogeneous test wave. This is a signed bilinear statement. It does not imply zero stored energy or zero stress inside the region.

## Which comparisons transfer?

- [Bernar, Crispino and Higuchi](https://arxiv.org/pdf/1405.3827v2), pp. 5 and 8, Eqs. (50) and (100), obtain a scalar-mode symplectic weight proportional to $\ell(\ell-1)(\ell+n-1)(\ell+n)$. For $n=3$ the polynomial is $km$. Their static de Sitter inner product uses a different normalization. The work coefficient above is derived directly. [Krasnov and Shaw](https://arxiv.org/pdf/2610.32692v1), pp. 1–2, Eq. (1), use a formal adjoint identity in four-dimensional constant curvature. The connection formulation and its reconstruction formulas are dimension specific.
- [Mukohyama](https://arxiv.org/pdf/hep-th/0006146v2), pp. 4–5, Eqs. (17) and (25), varies the metric and the embedding of the surface. [Hu, Lan and Guo](https://arxiv.org/pdf/2610.03798v1), p. 5, Eqs. (3.1)–(3.2), include the normal displacement times twice the extrinsic curvature in the induced polar metric. An outgoing core trace still needs the separate moving interface calculation. The four-dimensional ringdown problem supplies no five-dimensional transmission coefficient.
- [Le, Lau, Ajith and Yagi](https://arxiv.org/pdf/2612.06782v1), p. 16, Eqs. (A3)–(A4), distinguish density variation from directional pressure derivatives for elastic stars. [Le](https://arxiv.org/pdf/2605.25417v3), p. 6, Eq. (2.4), displays the equilibrium anisotropy term $2(p_t-p_r)/r$ in four dimensions. Here three angular directions give $3(p_t-p_r)/r$. [Pitre, Schneider and Poisson](https://arxiv.org/pdf/2604.05980v1), pp. 1 and 3, Fig. 1, find a growing quadrupole for sampled four-dimensional self-gravitating fluid shells. This motivates a separate stability check for each material and dimension.
- [Hintz](https://arxiv.org/pdf/2306.07715v1), pp. 1–2, Theorem 1.1 and Remark 1.2, relates spatially compact solvability for linearized Einstein equations on globally hyperbolic spacetimes to charges against Killing fields. A solution with causal support can still reach the exterior. [Blåsten and Liu](https://arxiv.org/pdf/1808.01425v3), p. 6, Eq. (2.5), describe monochromatic radiationless sources through Fourier data on a sphere. These results provide context for our local construction with restricted stresses in AdS. Its spacetime support follows from differential identities without using either global theorem.

## Search scope

On 19 December 2026 UTC, 27 targeted searches of the Firecrawl paper index returned 405 ranked records with 266 distinct primary identifiers. The [inventory](SOURCES.json) records the searches and 53 distinct versioned arXiv PDFs downloaded and hashed, including targeted follow-ups. We checked selected passages of the cited subset. The date filters can include revisions. Metadata can overlap. This is a bounded review and cannot establish novelty or observational validity.
