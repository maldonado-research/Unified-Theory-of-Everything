# Which environment could supply the drag?

The [material action](ACTION.md) assigns internal oscillators to each material element. It makes two independent choices. Their frequency distribution controls the memory of a disturbance. The density dependence of their energy fixes their pressure. A successful fit to the drag alone cannot determine both.

## What the oscillator construction inherits

[Hasegawa, equations (7)–(12) and (17)–(21)](https://arxiv.org/pdf/1108.1156v2) gives a classical bath with a nonlinear coupling. Set the oscillator masses to one, take his $c_i=\Omega_i\lambda_i$, replace his coupling function by $G(\phi)$ and evolve the oscillators in $\eta$. For $Y_i(0)=p_i(0)=0$ the memory contribution to the shell force is

$$
-c^{-4}g(\phi(\eta))\int_0^\eta K(\eta-s)g(\phi(s))\phi'(s)\,ds,\qquad g=G_\phi .
$$

Each factor of $g$ belongs to its own time. The initial displacement is measured from the shifted center. Taking $q_i(0)=0$ works here because $G(\phi(0))=0$. A classical thermal preparation would also give a fluctuating force.

[Das et al., equations (20)–(21)](https://arxiv.org/pdf/2006.14637v2) obtain the same exponential response from the continuum limit of an elastic chain, with strength one and relaxation time $1/\Lambda$ in our units. In the convention $K(s)=\int_0^\infty w(\Omega)\cos(\Omega s)\,d\Omega$ the corresponding Drude spectral density is

$$
J(\Omega)=\frac{\pi}{2}\Omega w(\Omega)=\frac{\Lambda^2\Omega}{\Omega^2+\Lambda^2}.
$$

The counterterm in the conformal energy is $G^2\int w\,d\Omega/2=\Lambda G^2/2$. Omitting it shifts the static potential by an amount that grows with the bandwidth. [Boyanovsky and Jasnow, equations (II.26), (II.28) and (B.10)](https://arxiv.org/pdf/1707.04135v2) also show why a quantum noise correlator needs information beyond the exponential drag kernel.

### A sign check for quantum work

[Talkner, Burada and Hänggi, equations (21)–(24)](https://arxiv.org/pdf/0803.2808v1) calculate work from two energy measurements. Their [erratum](https://doi.org/10.1103/PhysRevE.79.039902) reverses the sign of the final energy shift. In the [quantum calculation](QUANTUM.md), use the force coefficient $f_{\rm T}=-\lambda\sqrt{h\Omega/2}\,G$ in their notation, with $G(0)=0$. Their corrected shift $-|f_{\rm T}(L)|^2/(h\Omega)$ cancels the positive endpoint counterterm. Their excitation parameter obeys $|z|^2=|\beta|^2$. This leaves mean work $h\Omega|\beta|^2$ for one mode and preserves their work variance.

## A restriction from spatial homogeneity

Could ordinary spatial harmonics of one radiation field supply all the frequencies? For a free massless conformally coupled scalar on an Einstein cylinder of spatial radius $R_*$, [Herdeiro, Ribeiro and Sampaio, equations (11)–(13)](https://arxiv.org/pdf/0711.4564v2) give $\Omega_\ell=(\ell+1)/R_*$ with multiplicity $(\ell+1)^2$ on $S^3$. A spatially homogeneous source coupled locally and linearly to this field has mode coefficients proportional to

$$
\int_{S^3}Y_{\ell m}\,dV=\sqrt{\mathrm{Vol}(S^3)}\,\delta_{\ell0}\delta_{m0},
$$

by orthonormality with the normalized constant harmonic. A time-dependent overall conformal factor preserves this selection rule. Only one oscillator per such field responds. Its frequency is nonzero. Even the full tower would give a common period $2\pi R_*$ for a convergent cosine sum. Thus this particular coupling cannot produce the continuous Drude spectrum. Composite operators can excite pairs, inhomogeneous sources can couple to higher harmonics, and the internal frequencies in the action are extra degrees of freedom. Each alternative requires its own spectral calculation.

## Finite time and microscopic checks

- [Benderskii, Kotkin and Kats, equations (9)–(16)](https://arxiv.org/pdf/1211.6042v1) exhibit revival cycles for an equally spaced resonant spectrum. A discrete bath can imitate early damping and later return energy. Recurrence times depend on the chosen frequencies.
- [Chen and Cai, Theorems 2–3](https://arxiv.org/pdf/2610.29372v1) bound finite-time quantum observable errors using integrated correlation errors and discarded eigenvalues. Their 2026 preprint assumes centered Gaussian baths, product preparation, bounded kernels and bounded system coupling. Applying these bounds to the shell would require controlling those hypotheses and relating observable errors to crossing a threshold.
- [Laine and Procacci, equations (3.5)–(3.7) and (3.17)–(3.19)](https://arxiv.org/pdf/2102.09913v2) extract dispersive and friction terms from a retarded thermal correlator. [Nishii, Noumi and Sano, section 2.3](https://arxiv.org/pdf/2611.35959v1) relate transport, noise and thermodynamics in a 2026 warm-inflation preprint. A thermal interpretation here would require a state and these additional checks.
- [Calzada and Bargueño, equations (108)–(112)](https://arxiv.org/pdf/2612.14761v1) retain an initial force and discuss matching kinetic and potential terms in linearized gravity. Their December 2026 preprint assumes a stable bosonic environment around Minkowski space. The shell's nonlinear junction dynamics and stability remain separate questions.

## Search scope

On 13 December 2026, 27 Firecrawl paper-index queries returned 270 entries with 220 distinct identifiers. Seven queries used a 2026 date filter. The [search record](SOURCES.json) lists the ordered results and hashes of 27 versioned arXiv PDFs retrieved for selective review. Ten are cited here. Two additional web searches checked the quantum work paper and its erratum. Identifiers can overlap across indexes. This targeted comparison cannot establish priority.
