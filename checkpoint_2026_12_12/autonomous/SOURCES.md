# What autonomous coupling would require

The key distinction for the shell is between a local rule that balances energy and a physical medium that implements it. A fluid action provides a useful test. It fixes the pressure and the reversible scalar force together, so it also constrains the possible release profiles.

## A comparison that fixes the density dependence

[Brown, equations (2.5)–(2.8)](https://arxiv.org/pdf/gr-qc/9304026v1) obtains the perfect-fluid stress by varying the metric with a conserved number current. [Böhmer, Tamanini and Wright, equations (27) and (33)–(35)](https://arxiv.org/pdf/1501.06540v2) add an algebraic scalar coupling. In signature $(-,+,+,+)$ an interaction energy density $f$ gives $p_f=n f_n-f$ and contributes $-f_\phi$ to the homogeneous scalar acceleration. Here $n>0$ is the proper number density and the derivative with respect to $n$ holds the specific material labels fixed.

**Application to this model.** Consider only the reversible release, with a conserved current $nU^\mu$ and an advected label $\alpha$ fixed along each worldline. Define $D=U^\mu\nabla_\mu$, $\theta=\nabla_\mu U^\mu$, $u=D\phi$ and

$$
f=\tfrac12 n^{4/3}[\alpha-g(\phi)]^2,\qquad
x=n^{2/3}[\alpha-g(\phi)] .
$$

Then $p_f=f/3$, and $Dn=-n\theta$ gives

$$
Dx+\tfrac23\theta x=-b u,\qquad -f_\phi=b x,\qquad b=n^{2/3}g'(\phi).
$$

The opposite work terms cancel for any differentiable choice of $g$. This is a candidate for an energy-conserving rotation with radiation pressure. It supplies a **restriction** as well. Within this single-current algebraic ansatz $p_f=f/3$ requires $f=n^{4/3}F(\alpha,\phi)$, so on a nonzero smooth branch $b=-f_\phi/x$ carries the same $n^{2/3}$ factor. In a homogeneous shell it scales as $a^{-2}$ times a function of the label and field. A prescribed rate depending only on $\phi$ need not be produced by this action. Inserting an independent switching variable into $f$ also demands accounting for the work from its derivative.

This example assumes a pre-existing conserved current and a stored label at release. It leaves open their preparation from the vacuum, the dynamics of writing and the origin of the coupling. At $\alpha=g$ the coherent stress vanishes and this component alone cannot define a fluid rest frame. The comparison does not change the rate law or the trajectories tested here.

## A gauge-field example with the same scaling

[Tishue and Caldwell, equations (1), (4)–(9)](https://arxiv.org/pdf/2208.11129v1) use three orthogonal Abelian gauge fields and a Chern–Simons interaction in a spatially flat cosmology. In their notation the comoving magnetic amplitude $B_i$ is constant and $E'=c B_i\chi'$ in conformal time, with $c=\alpha/(2\pi f)$ a gauge coupling. Here $\alpha$ and $f$ are the paper's parameters. In proper time, take $u=\dot\chi$, $x=-\sqrt3 E/a^2$ and $b=\sqrt3 c B_i/a^2$. Then the reversible equations are
$$
\dot x+2Hx=-bu,\qquad \dot u+3Hu+V'(\chi)=bx,\qquad
\epsilon_{\rm gauge}=x^2/2+\rho_B=3p_{\rm gauge},\qquad
\rho_B=3B_i^2/(2a^4).
$$

The coherent electromagnetic state has radiation pressure and the paired work terms cancel exactly. But $|b|=|c|\sqrt{2\rho_B}$ ties the rate to a magnetic energy budget. The flat-space reduction preserves $B_i=0$ if that was the initial value. This construction cannot supply a nonzero coupling from an empty gauge sector by writing only the electric variable. The spatial geometry is also different.

## Heat, momentum and propagation

- [Bastero-Gil et al., equations (2.14)–(2.16)](https://arxiv.org/pdf/1401.1149v2) use a covariant scalar exchange proportional to $\nabla_\nu\phi$ and include a stochastic force. Its time projection gives heating and its spatial projection fixes momentum exchange. For a deterministic bath with $\rho\propto T^4$, $\theta=3H$ and $T>0$, our equation $D\rho+4\rho\theta/3=Q$ implies $T\nabla_\mu(sU^\mu)=Q$ with $s=4\rho/(3T)$. For the bath receiving the writing residual and scalar heat, $Q$ includes the squared residual plus $\gamma u^2$. If storage leakage also thermalizes in that bath, add the leakage power to $Q$. This verifies the sign of local entropy production. Noise and behavior at $T=0$ require additional assumptions.
- [Nishii, Noumi and Sano, November 2026 preprint, equations (2.57), (2.64)–(2.67) and (3.4)](https://arxiv.org/pdf/2611.35959v1) show that the symmetric part of their scalar transport matrix contributes to entropy production. The antisymmetric part drops out. Their reaction currents link scalar damping, fluid heating and charge evolution, with fluctuation constraints on the damping. This gives a comparison for the reversible and dissipative terms. Their thermal environment, charges and spatially flat gravitational equations differ from this shell.
- [Calzetta and Thibeault, equations (33)–(34) and (52)](https://arxiv.org/pdf/hep-ph/0012375v2) separately constrain entropy production and causal propagation in a divergence-type scalar–fluid theory. [Disconzi and Shao, section 5.1](https://arxiv.org/pdf/2308.09851v1) state the relativistic Euler conditions $p+\epsilon>0$ and $0<\partial p/\partial\epsilon\le1$ at fixed entropy per particle. For a radiation fluid at positive density the acoustic speed is $1/\sqrt3$. The scalar light cone and advected quantities must also be included. A coupling depending on derivatives such as $\theta$ can change the characteristic matrix. The Euler result alone cannot certify such a system or the zero-density front.
- [Koivisto, Saridakis and Tamanini, equations (4.2)–(4.4)](https://arxiv.org/pdf/1505.07556v1) distinguish a partial sound-speed derivative from the pressure response to coupled perturbations. The algebraic example above gives $n f_{nn}/f_n=1/3$ at $f_n\ne0$. This derivative does not test the full coupled evolution.

## Capture and switching comparisons

- [Lannebère and Silveirinha, “Trapping a light bit”, equations (3)–(4) and Figure 3](https://doi.org/10.1038/ncomms9766) analyze a nonlinear optical resonator whose field changes its radiation loss. Self-tuning selects a stored amplitude, excess energy can leave and material absorption limits retention. This is a useful example of intensity-dependent trapping. The shell separately assumes that unmatched energy becomes internal radiation.
- [Hayran and Monticone, coupled-mode analysis around equation (6)](https://arxiv.org/abs/2006.03699) include possible work from external modulation through a separate rate $\gamma_{\rm ext}(t)$. Their time-modulated model motivates tracking any work done by a physical controller even if the chosen amplitude equations conserve energy exactly.
- [Woods and Horodecki, Theorems 1–2](https://arxiv.org/pdf/1912.05562v2) embed a controlled quantum operation in a larger time-independent system and bound errors and back-reaction for a specified class of catalytic operations. The transferable question is whether the controller changes state. Their finite quantum clock does not assign a switching cost to this classical shell.

## Search record

On 12 December 2026, 35 bounded Firecrawl paper-index queries returned 350 entries and 288 distinct identifiers. Multiple identifiers can denote the same study, and the raw returns include off-topic records. Two queries used date filters for newer work. [SOURCES.json](SOURCES.json) records the search strings, identifiers in returned order, three targeted passage queries and hashes of 16 versioned arXiv PDFs retrieved for selective checks. The two optical comparisons use indexed full-text passages. One other passage query lacked licensed text and supplied no claim. The search is selective and does not establish priority.
