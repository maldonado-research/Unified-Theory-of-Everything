# What must the two clocks already share?

A signal prepared to cancel one local expansion history can encode both the marker and a time origin in its initial data. The harder test is to specify **how much information was shared, how it arrived, and what the source would do if the marker changed after preparation**. The papers below help separate these questions. Page numbers count PDF pages of the linked versions. The December 2026 papers are treated as preprints.

## What is already known about cancellation in gravity?

A close precedent is [Koyama and Soda](https://arxiv.org/pdf/hep-th/0108003v2), pp. 11–12, Eqs. (4.8)–(4.16), and p. 23. In their low-energy braneworld example a choice of bulk coefficients makes the two scalar metric potentials on the brane vanish while matter perturbations remain. Their bulk mode has $2k^2+3m^2=0$ and diverges at the AdS horizon. Regularity there matters. In this project the [short rise](LIMIT.md) concerns a single expansion observable on a moving shell for a finite time. Its leading shape $S(z)\int_0^z S(v)\,dv$ is tied to the transfer law. It does not imply that both metric potentials vanish or that a global regular completion exists.

Two other distinctions affect that comparison.

* [Kodama, Ishibashi and Seto](https://arxiv.org/pdf/hep-th/0004160v3), pp. 17–18, Eq. (168), turn a scalar matter condition at a reflection-symmetric brane into a differential boundary condition on the bulk master variable. [Deffayet](https://arxiv.org/pdf/hep-th/0409302v2), pp. 10–11, Eqs. (17)–(20) and §3.2, explains how extra derivative variables in such a formulation constrain the initial values. Our [transmission through dust](../../checkpoint_2026_12_15/incident/TRANSMISSION.md) requires its own matching equations on the two sides. Counting free traces independently of these equations would overstate the control available.
* [Chu and Koyama](https://arxiv.org/pdf/1906.09361v2), pp. 14 and 19, exhibit an AdS example where a reflected wave cancels the direct retarded perturbation for observers reached by both. The [timing test](../emitter/TIMING.md) ends before such a return. It tests a separately prepared incoming wave.

### Check on the equation being propagated

[Ishibashi and Wald](https://arxiv.org/pdf/hep-th/0402184v4), pp. 14, 24 and 26, Eqs. (43), (45), (124)–(127), identify the scalar **gravitational** sector in five-dimensional AdS with $\nu^2=0$, $\sigma^2=(\ell+1)^2$. Their radial angle is complementary to $x=\arctan r$ in this project. In units of the curvature radius, this gives

$$
 4P=\frac{\ell(\ell+2)+3/4}{\sin^2 x}-\frac{1/4}{\cos^2 x}.
$$

The factor four follows from $U=T-x$, $V=T+x$. This checks both the coefficient and the placement of the negative term in the translated-ray equation. See also [Kodama and Ishibashi](https://arxiv.org/pdf/hep-th/0305147v3), p. 8, Eqs. (3.5)–(3.7), for the mass-dependent potential. Continuing all the way to infinity would require a boundary prescription. Ishibashi and Wald discuss the critical case on pp. 33–35, Eqs. (164) and (171). [Nützi](https://arxiv.org/pdf/2612.09801v1), pp. 2–3 and 9, Theorem 1, studies long-time decay with dissipative boundary conditions in **four** spacetime dimensions. Those estimates cannot establish stability of the five-dimensional material construction.

Retardation also need not mean a pure time shift. [Gal’tsov and Khlopunov](https://arxiv.org/pdf/2109.10586v2), p. 3, Eq. (9), give a flat five-dimensional scalar Green function with support inside the light cone. [Boybeyi et al.](https://arxiv.org/pdf/2611.23407v1), pp. 5–6, §IV and Fig. 2, evolve the interior tail on a characteristic wedge in an expanding universe. The geometries and fields differ. Here the potential $P$ supplies a specific integral term and the time translation moves **both** null arguments. [Kian, Liu and Yamamoto](https://arxiv.org/pdf/2105.11987v1), p. 8, illustrate the convolution support argument for inverse sources. In the present timing proof one must first continue to a static cylinder to obtain an ordinary convolution.

## A common cause and a new message give different tests

[Allen et al.](https://arxiv.org/pdf/1609.09487v2), p. 3, Fig. 1, illustrate the classical common-cause graph. [Cotler et al.](https://arxiv.org/pdf/1811.05485v2), p. 14, Eq. (11), ask whether varying a local operation changes the observation elsewhere. Their formalism concerns quantum systems. A classical test here is to hold the earlier source data fixed and vary a later allowed marker input outside the source's past. Under linear response the already emitted trace is unchanged. Two marker histories whose required traces differ cannot both be hidden by that preparation. This test requires an allowed independent variation satisfying the gravitational constraints.

The [shared angular field](ANGLES.md) takes a different route. With $D=-\Delta_{S^3}$ it generates $D(D-3)\psi$ and $-(b+dD)\psi$ at the two sites. Both outputs are then local derivatives of earlier data. This is a possible correlation, still requiring a mechanism to prepare the same $\psi$ and angular orientation.

* [Cohl and Palmer](https://arxiv.org/pdf/1405.4847v3), p. 13, Eq. (4.7), give the hyperspherical addition theorem. On $S^3$ its normalized zonal factor is $\sin(n\theta)/(n\sin\theta)$ for $n=\ell+1$. [Chen et al.](https://arxiv.org/pdf/1202.4052v1), p. 8, Lemma 2.1, explain the support of spectral multipliers built from finite-speed wave propagation. These facts support the auxiliary angular wave filter. The reach estimates in this checkpoint depend on the particular multiplier and the removal of degrees zero and one.
* [Maeda and Martínez](https://arxiv.org/pdf/1810.02487v5), p. 8, Lemma 2, formulation DEC6, justify the two future-null-vector test used in the [radial momentum bound](RADIAL.md). As a separate equation check, [Maliborski and Rostworowski](https://arxiv.org/pdf/1303.3186v2), p. 2, Eq. (2), give the radial massless scalar evolution. In pure AdS with four space dimensions its divergence coefficient is $\partial_x\log\tan^3 x=3(r+1/r)$. This checks the example approaching the initial momentum deficit. A stationary component would require additional dynamics.

## Can ordinary clocks produce the required correlation?

The static lapse $N$ sets $ds=N\,dT$. In the [emitter action](../emitter/ACTION.md), choosing a proper frequency $n\pi/(LN)$ at each radius makes the coordinate frequencies agree. The initial phases and the detailed waveform remain independent inputs. Actual clock comparisons illustrate three extra operations.

* **Transfer.** [Ushijima et al.](https://arxiv.org/pdf/2612.26534v1), pp. 2 and 5, report comparing optical clocks via a 574 km phase-stabilized fiber link. [Hanel et al.](https://arxiv.org/pdf/2612.01548v1), pp. 2 and 4, track pulse timing and repetition rate, with a whole-period ambiguity requiring additional information. A precision measured after many updates cannot be assumed at first contact.
* **Adjustment.** [Ham](https://arxiv.org/pdf/2612.22490v2), pp. 2–3 and Fig. 1, separates phase alignment and frequency tuning in a feedback circuit. [Aristov, Alexandrov and Lagoudakis](https://arxiv.org/pdf/2612.05863v1), pp. 2–4, Eqs. (1) and (3), distinguish local condensation, phase transport and collective locking in a polariton system. The material speeds do not transfer to gravity. The distinction suggests counting only the time remaining **after arrival** for adjustment.
* **Readout.** [Lee and Zurek](https://arxiv.org/pdf/2408.03363v2), p. 5, Eq. (16), combine Doppler, Shapiro and Einstein terms in a laser interferometer's proper-time observable. A clock comparison by transmitted light would require a propagation and readout model beyond the local expansion comparison used here.

For a nonlinear medium, [Nakao, Yanagita and Kawamura](https://arxiv.org/pdf/1406.0274v1), p. 3, Eqs. (7)–(11), reduce weakly coupled reaction-diffusion rhythms to an averaged phase-difference equation. [Nakao](https://arxiv.org/pdf/2104.11546v1), p. 6, Eqs. (17)–(20), retains amplitude response for a near-resonant drive. [Nakao, Arai and Kawamura](https://arxiv.org/pdf/0705.2475v1), p. 3, Eq. (14), derive a stationary phase-difference density under common and independent noise, with possible clustering. Each example needs model-specific dynamics. A diffusion equation would also need replacement or justification at scales where a causal front matters.

Our [finite-time comparison](LOCKING.md) starts directly with a scalar phase equation. It asks how wide the set of successful initial phases can be by a deadline. Existence of a stable fixed phase or a sharply peaked stationary distribution alone supplies no such time guarantee. An autonomous medium proposed as a source must still produce the correlated stress, satisfy conservation and remain stable against amplitude disturbances.

## Which quantum limits apply?

[Chiribella et al.](https://arxiv.org/pdf/1008.0967v3), pp. 3–4, §II, analyze remote synchronization with finite shared resources. [Oujaa et al.](https://arxiv.org/pdf/2510.16895v2), p. 2, Fig. 1 step 6, explicitly include a classical broadcast of the sender's result. A shared quantum state and a usable timing message are distinct resources. [Berger](https://arxiv.org/pdf/2612.16548v1), p. 10, §7, explicitly leaves nonspherical shell deformations and gravitational radiation open. The [finite reference test](QUANTUM.md) treats the reference as given and does not establish its gravitational backreaction.

There are two separate optimization problems.

1. **Mean waveform error.** [Bužek, Derka and Massar](https://arxiv.org/pdf/quant-ph/9808042v2), p. 3, Eqs. (7)–(10), use a spectral cost matrix for clocks. [Qian and Gagatsos](https://arxiv.org/pdf/2606.18169v1), p. 3, Theorems 2–3 and Eqs. (11)–(13), give a Toeplitz maximization for covariant measurements with nonnegative cosine rewards. The normalized stress powers here are precisely such rewards. The checkpoint applies that structure to the actual odd tones, including the effect of fitting a gain and bounds for unrestricted output.
2. **Landing in an arc.** [Smith, Barnes and Arvidsson-Shukur](https://arxiv.org/pdf/2505.00764v1), p. 3, Table I and Eqs. (15)–(16), give the threshold-loss Fourier coefficients. Their signs vary, so the positive-reward argument alone does not cover this loss. [Karnik, Romberg and Davenport](https://arxiv.org/pdf/2006.00427v2), p. 3, Eq. (1), give the discrete prolate concentration matrix. [Patel et al.](https://arxiv.org/pdf/2403.18927v3), p. 9, and [Kristjuhan and Berry](https://arxiv.org/pdf/2601.16474v3), p. 6, Eq. (14), use its top eigenvector in phase estimation. With fractional width $w$, their bandwidth conventions translate to $W=w/2$ in the first matrix and half-angle $d=\pi w$ in the last. The entries are $\sin(\pi w(j-k))/[\pi(j-k)]$ off the diagonal and $w$ on it. Moving the arc only conjugates by a diagonal unitary. The spectrum is unchanged.

These spectral methods have direct precedents. The substantive comparison is how a given source spectrum and allowed preparation time change the performance criterion. A clock that misses a chosen window can still give a small waveform error, and a small integrated stress error alone does not certify a bound on the peak expansion.

## Search record

[Searches and PDF fingerprints](SOURCES.json) record 57 targeted Firecrawl paper searches, including ten with a 2026 date filter. The 714 ranked entries contain 620 distinct index identifiers. Multiple identifiers can refer to the same work. We retrieved 63 versioned arXiv PDFs, checked specific passages in the cited subset and cross-checked 14 metadata records in INSPIRE. These are bounded search results through 18 December 2026. They cannot establish priority, peer review or empirical support for the shell model.
