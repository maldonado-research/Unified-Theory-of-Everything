# Which measurements reveal internal memory?

A useful control is to prepare the same visible data twice and then compare the responses when the drive is off. A second control is to check the response to a change of clock. The [prescribed histories](HIDDEN.md) give both tests for the finite oscillator model.

## Matching data and observing a return

[Degro and Dzubiella](https://arxiv.org/pdf/2612.11231v1) (December 2026 preprint, PDF p. 3, Eqs. 8–10) switch the force on a harmonically confined system when the mean position reaches its final equilibrium value. In terms of the normalized relaxation function $\phi_x$, their subsequent Kovacs response is
$$
 K^*(t)=\frac{\phi_x(t)-\phi_x(t_w)\phi_x(t-t_w)}{1-\phi_x(t_w)},\qquad t\ge t_w .
$$
A single exponential **relaxation function** makes this vanish. An exponential **memory kernel** alone need not produce that relaxation law. The transferable idea is the matching condition. Here the matched quantities include stored energy, the drive coordinate, its derivative and the instantaneous oscillator force. Subsequent force differences test the hidden phases. The pulse and its bounds follow from the wall spectrum.

[Aranda-Lozano et al.](https://arxiv.org/pdf/2611.13465v1) (November 2026 preprint, PDF p. 3, Eqs. 7b and 9a–b) derive a delayed response for an atom at the center of a cavity. The odd modes form a half-offset frequency lattice. Their approximation with flat coupling near resonance and a rotating carrier produces a train of delays with phases. For one unperturbed wall group the bare frequencies are $(n+1/2)2\pi/T$. Each cosine therefore changes sign after $T$, even in a finite sum with Lorentzian weights. The spread of periods and frequency changes in [the chosen family](../../checkpoint_2026_12_14/net/SPECTRA.md) require a separate estimate.

## The clock and the origin of the force

[Hasegawa](https://arxiv.org/pdf/1108.1156v2) (PDF p. 5, Eqs. 7–10) derives nonlinear dissipation by eliminating shifted harmonic oscillators. With unit masses, couplings $c_i=\Omega_i\lambda_i$, coupling function $G$ and quiet shifted initial data, the deterministic convolution has weights $\lambda_i^2$ and input $dG/d\eta$. The local clock and force prefactor $c^{-4}$ follow from [the material action](../../checkpoint_2026_12_13/bath/ACTION.md).

[Dyre](https://arxiv.org/pdf/1504.05930v4) (PDF p. 2, Eqs. 1–2) writes the history term in glass aging as an integral of a kernel of material-time difference against the change in temperature. The corresponding wall integral is $\int K(\eta(t)-\eta(s))\,dG(s)$. Varying the argument involves the **difference** of the two clock changes. The differential already includes the measure, as can be checked by the cancellation in [the tangent calculation](KERNEL.md). This simplification depends on the shared clock. [Meyer, Voigtmann and Schilling](https://arxiv.org/pdf/1706.00658v5) (PDF p. 4, Eqs. 24–25) obtain a generally two-time kernel for nonstationary dynamics.

Wave propagation can also carry memory. [Remazeilles](https://arxiv.org/pdf/0807.4238v2) (PDF p. 7, Eqs. 5–8) eliminates a bulk degree of freedom to give $K_{\rm bulk}=-P_2 G_{\rm bulk}P_1$ on the brane. That retarded interaction has a different origin. Holding the drive fixed in the oscillator test removes the need to infer a material effect from a [returning bulk wave](../return_wave/00_READ_FIRST.md).

## Two independent numerical limits

**Mode count.** [De Vega, Schollwöck and Wolf](https://arxiv.org/pdf/1507.07468v2) (PDF p. 7, Eq. 35) estimate a time horizon $2(2N_b-1)/(b-a)$ for an orthogonal-polynomial discretization over a finite band $[a,b]$. [Woods and Plenio](https://arxiv.org/pdf/1508.07354v2) (PDF p. 6, Theorem 1) bound errors in bounded quantum observables for Gauss discretization. Neither result controls the turn time for this evenly spaced, classically driven spectrum. Here increasing the mode count at fixed spacing still leaves the common return at $T$.

**Time step.** [Hochbruck and Ostermann](https://arxiv.org/pdf/1709.01000v2) (PDF p. 11, Theorems 4.6–4.7) require regularity of the transformed integrands for uniform Lawson convergence. Exact rotation of each homogeneous mode leaves a quadrature problem for the drive. [Lee and Appelö](https://arxiv.org/pdf/2607.13580v2) (November 2026 revision, PDF pp. 4–5, Eq. 3.4 and following) integrate the oscillatory carrier against a Hermite interpolant of the amplitude. The constant-amplitude moment $\int_0^\Delta e^{i\nu t}dt$ vanishes at $\nu\Delta=2\pi$, where the sampled Simpson rule gives $-\Delta/3$. This supplies a simple independent check for the aliasing example in [the pulse test](HIDDEN.md).

## Search scope

The [search record](SOURCES.json) lists 20 targeted paper searches on 15 December 2026, including four with date filters. The 200 ranked hits contained 180 distinct primary identifiers. Different indices can assign different identifiers to the same paper. The record gives versioned links and SHA-256 hashes for 32 selected PDFs, four reused from earlier searches. This comparison uses specific passages of ten papers. The search is selective and cannot establish priority, empirical support for the model or an exhaustive literature review.
