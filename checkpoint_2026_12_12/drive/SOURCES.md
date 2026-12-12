# What can a passive incident pulse prepare?

The [driven model](MODEL.md) sends power $j^2$ into the shell and drives a material variable with the signed amplitude $j$. Three questions matter. What fixes the relative coefficients? Does a finite pulse have to heat the bath? Which part of the construction follows from gravity?

The [search ledger](SOURCES.json) records 16 focused Firecrawl Research queries on 12 December 2026, with 160 hits across 149 distinct primary identifiers. Several identifiers may refer to the same study. We checked selected passages in 11 primary PDFs, including recent preprints. Equation numbers below refer to the linked versions. The shell calculations following the comparisons are our own.

## The input and the sum of squares

[Yamamoto and James](https://arxiv.org/pdf/1403.1698v2), Eqs. (2), (16)–(19), derive a passive linear memory with incident and outgoing amplitudes. Set the oscillator frequency to zero, take a real coupling $\sqrt 2 f$ and normalize the real stored amplitude as $z=x_1/\sqrt2$. With fixed coefficients and all other forces suppressed, their equations give

$$
\dot z=-f^2 z-\sqrt2 f j,\qquad y=j+\sqrt2 f z,\qquad
\frac{d}{dt}z^2=j^2-y^2 .
$$

This accounts for the relative factor of two in $\dot x_1$. In the shell model $y^2$ contributes to the **internal** bath. It is never subtracted as radiation escaping to the exterior. This assignment and the dependence of $f$ on the state are modeling choices. No quantum state transfer is inferred.

[Kiilerich and Mølmer](https://arxiv.org/pdf/1902.09833v3), Eq. (3), give a virtual receiving cavity whose coupling has magnitude $|v(t)|/\sqrt{\int_0^t |v(s)|^2 ds}$ for a specified mode $v$. If the mode begins as $v(t)=ct^m+O(t^{m+1})$, with $c\ne0$ and integer $m\ge0$, this magnitude grows as $\sqrt{(2m+1)/t}$ toward the onset. Our coupling vanishes at first light. The distinction matters for an initially empty receiver.

## A finite pulse must feed the bath

Take a regular finite interval $[0,T]$ from the empty initial state with $a>0$, bounded $H,e$, nonnegative scalar potential and the material domain in [the response law](../compression/RESPONSE.md). Define $e=V+u^2/2+r$, $K=r+p$ and $S=a^4\rho$ with $\rho=r-|x|^2/2$. The exact equations imply

$$
\dot e=j^2-3H(u^2+K),\qquad
\dot S=a^4[(j+fx_1)^2+f^2x_2^2] .
$$

If $S(T)=0$, monotonicity from $S(0)=0$ forces $j=-fx_1$ almost everywhere. The bounds $N\ge\delta>0$, $|x|^2\le 2r$ and $0\le K\le 2r$ then give

$$
j^2\le 2(\epsilon/\delta)^2e^2,\qquad
\dot e\le [6|H|+2(\epsilon/\delta)^2 e]e .
$$

Grönwall's inequality and $e(0)=0$ force $e=0$ and hence $j=0$ almost everywhere. **Every pulse with positive integrated power deposits strictly positive comoving bath energy.** This holds for both signs of $H$ and for pulses without a power-law onset.

Strict heating alone cannot decide whether contraction reverses.

## Which inputs are physical?

- [Gergely and Keresztes](https://arxiv.org/pdf/hep-th/0601217v1), Eqs. (28)–(29), include the incident flux in the energy balance of a totally absorbing closed Friedmann brane. [Keresztes, Képíró and Gergely](https://arxiv.org/pdf/hep-th/0603223v1), Eqs. (9)–(14), allow transmission. Their absorbed power carries the factor $1-\varepsilon$ for transmission fraction $\varepsilon$, and acceleration also involves the bulk mass difference. Changing the absorbed fraction in our energy equation alone would leave the junction equations unchecked.
- [Roth et al.](https://arxiv.org/pdf/2206.01760v1), Eqs. (3)–(8), use opposite four-forces for matter and radiation. Such a stress balance fixes deposited energy and momentum. It cannot distinguish $j$ from $-j$ for the same null stress. A coherent signed input requires more information about the source.
- [Faraoni, Giusti and Fahim](https://arxiv.org/pdf/2012.09125v1), reply on pp. 3–4, Eqs. (2)–(6), show the obstruction for an exact free massless scalar with null gradient in spherical four-dimensional Vaidya spacetime. [Touati](https://arxiv.org/pdf/2402.17530v2), §1.5 and Theorem 1.3, constructs vacuum metrics approaching specified small-data Einstein–null dust backgrounds by geometric optics. Such a limit does not supply the phase of a finite pulse in this higher-dimensional gap.

## Further tests suggested by the literature

[Pala et al.](https://arxiv.org/pdf/2612.07796v1), 4 December 2026 preprint, Eq. (3) and §§3–5, deposit jet energy and momentum in a relativistic fluid and leave direct forcing of the viscous variables open. Their comparison separates cells that fail a necessary condition from cells whose causality is undecided. For this shell the positive-density characteristic test leaves the vacuum interface open. [Gavassino](https://arxiv.org/pdf/2501.12543v2), Eqs. (19)–(22) and Theorems 4–5, explicitly assumes positive thermodynamic variables for a different bulk model. [Cordeiro et al.](https://arxiv.org/pdf/2607.05639v2), Theorems 1, 4 and 6, separate causality, strong hyperbolicity and local well-posedness for transient shear and bulk theories. Their criteria cannot be applied to this material without a new principal-system analysis.

A spatial extension also needs an explicit fluctuation spectrum. [Wei and Guo](https://arxiv.org/pdf/2602.04586v2), Eqs. (2.2)–(2.8), specify the initial extra scalar field separately and hold its physical cutoff fixed when refining the grid. The same control would help distinguish a change of numerical resolution from a change of physical initial data on the shell.
