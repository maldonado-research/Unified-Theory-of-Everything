# Can one amplitude detect every donor mixture?

One real response can be large on a selected range of pulses and vanish for another mixture. A second question is whether a receiver sensitive to two pulses can also distinguish them. Here we separate these tests from the dynamics that actually store energy.

## The full circle has a blind direction

Let $y(\alpha)$ be a continuous real output for a donor with initial mode amplitudes $c_\alpha=(\cos\alpha,\sin\alpha)^T$. Suppose reversing both amplitudes reverses the output, so $y(\alpha+\pi)=-y(\alpha)$. Then some angle gives $y=0$, by the intermediate value theorem. With the [two-mode source](../drive/GEOMETRY.md) every angle has nonzero integrated power. If the initial linear term in the incident signal vanishes, the cubic term is nonzero by [the first-light calculation](../drive/VACUUM.md).

This conclusion permits a moving geometry and nonlinear response **if the full map has the stated symmetry**. In particular it applies to a fixed linear amplitude measured after a sign reversal that leaves the clock and metric unchanged, as in a radiation-only launch driven by $j^2$. It need not apply to a sign-asymmetric scalar potential, to energy itself, or to two independent amplitudes measured together.

## Two templates on one fixed trajectory

Compute a pure radiation trajectory at the center angle $\alpha_0$. Use $\dot e=j^2-4He$, $\dot H=a^{-2}-2\mu a^{-4}-4(1+e)e-j^2$ and the [earlier donor constants and clock](../wave_capture/NUMERICS.md). Fix this trajectory, including $a$ and $\sigma=ds/dt>0$, for the following waveform tests. Here $s$ and $t$ are donor and wall proper time from first light.

Let $Z$ be the $4\times2$ fundamental matrix of the donor with $Z(0)=(I_2,0)^T$ in block notation. Its lower block $Z_v$ maps initial displacements to velocities. With donor couplings $G$, define

$$
q=-Z_v^TG,\qquad
Y_c(s)=\sqrt{E_0 a(s)\sigma(s)}\,q(s)^Tc,\qquad
K=\int_0^{4\pi/\omega} E_0 a\sigma\,qq^T\,ds .
$$

This weight is fixed by $Y_c^2 ds=a^4j_c^2dt$. Thus $\langle Y_c,Y_d\rangle=c^TKd$ in real $L^2(ds)$. The two donor signals are independent by their first and third derivatives at zero, so $K$ is positive definite. The [calculation](check_readout.py) gives

$$
K\simeq\begin{pmatrix}6.35390084&-0.22954682\\-0.22954682&7.40826698\end{pmatrix}.
$$

Only the center waveform is required to agree with its self-consistent geometry here. Other waveforms probe this same prescribed weight. The test does not superpose gravitational solutions.

### Sensitivity over the tested interval

Write $u_\nu$ for the unit waveform of the launch at $\alpha=\alpha_0+\nu(\alpha_1-\alpha_0)$. For a real unit readout $k$, the squared overlap is $|\langle k,u_\nu\rangle|^2$. For the original factor interval $[-1.5,2.5]$,

$$
\max_{\|k\|=1}\min_\nu |\langle k,u_\nu\rangle|^2
=\frac{1+\langle u_{-1.5},u_{2.5}\rangle}{2}
\simeq 0.9689673 .
$$

The two endpoints span an acute angle. The unnormalized donor directions between them are positive combinations of the endpoints, a property preserved by the linear map to waveforms. Hence the normalized sum of the two unit endpoints attains the displayed guarantee. Conversely the smaller squared endpoint projection cannot exceed their average. The maximum average is the largest eigenvalue of the mean of the two unit outer products, equal to the right side. A unit readout is an ideal projection bound. Whether a passive physical receiver can realize it with finite rates is a separate question.

### Selectivity between the reference pulses

Treat the center waveform as an unwanted direction and require zero output on it. The best squared overlap with the offset waveform is

$$
\max_{\|k\|=1,\ \langle k,u_0\rangle=0}|\langle k,u_1\rangle|^2
=1-\langle u_0,u_1\rangle^2
\simeq 0.00784149 .
$$

Subtract the component along $u_0$ and normalize the remainder. Cauchy–Schwarz proves optimality. Strong sensitivity to both templates and discrimination against one of them are different design objectives. These numbers concern ideal readouts, without a noise model, a detection probability or a prediction of a bounce.

## A control at unchanged power

If only the power envelope were known, a pulse with two sign changes could leave **both** template amplitudes zero. Normalize the center waveform $u_0$ and let $Q(p)$ denote the time by which fraction $p$ of its squared norm has arrived. The [positive signal](../drive/OVERLAP.md) makes the quantile continuous. Reverse the sign only between $Q(p)$ and $Q(p+1/2)$ for $0\le p\le1/2$. This makes the center projection zero. The projection onto an orthogonal second direction varies continuously and takes opposite values at the two extremes. Some $p$ therefore gives zero for both. The computed switch times are about **0.10862839 and 0.21073965 of the donor duration**. The imposed sign changes preserve $j^2$ pointwise but lie outside the prescribed two-mode family.

More generally, fix a square-integrable real pulse envelope and allow arbitrary signs. For a continuous odd response into $\mathbb R^m$, at most $m$ sign changes suffice to make every component zero. For $\xi\in S^m$ use $m+1$ consecutive intervals of relative lengths $\xi_i^2$ and signs $\operatorname{sgn}(\xi_i)$. Zero-length intervals have no effect. The resulting pulse depends continuously on $\xi$ in $L^2$ because moving boundaries only alter the waveform on sets of vanishing measure. Composing with the response gives an odd continuous map $S^m\to\mathbb R^m$, which has a zero by Borsuk–Ulam. This is the standard sign-partition argument behind the Hobby–Rice theorem. See [Frick and Superdock](https://arxiv.org/pdf/1906.04417v2), Theorem 1.1 and the discussion of Pinkus. Arbitrary signs are an adversarial control. The assumed donor cannot tune its sign at will.

## Checks borrowed from the other projects

- The [AntiMatter transport exercise](https://github.com/maldonado-research/AntiMatter/blob/69c01f5e3fb6567933383cbaca8b1760371c34d8/research/rounds/2026-10-01_transport_gate/README.md) tracks signed source histories. The quantile test above uses the actual weighting of the pulse instead of dividing its duration in half.
- The [HRF projection result](https://github.com/maldonado-research/black-holes-hrf/blob/04436742ebc8c20f7e3ff201f1d9c98e8761a25f/research/v72/GW250114_V72_THEOREM_AND_PROOF.md), Corollary 2.1, removes an unwanted direction before measuring separation. Here the inner product comes from the comoving energy. No gravitational-wave measurement enters the calculation.
- The [DMDE source test](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/research/rounds/2026-10-02-source-adapter-preflight/README.md) distinguishes a cutoff specified on one clock from a cutoff implemented on another. Here the cutoff is at the specified donor time and the weight includes the proper-time conversion.
- The [coupled scalar calculation](https://github.com/maldonado-research/faster-than-light/blob/65c0e6b0ac60f20e43e3992584d73d27d77b13c3/docs/COUPLED_SCALAR_RESPONSE.md) separates the support of a response from its amplitude. A projection of zero here gives no bound on propagation speed. No faster-than-light degree of freedom is assumed.

Run `python -B check_readout.py` with the repository dependencies. The script integrates the center trajectory and the two waveform basis columns with DOP853 and Radau. It checks the wall constraint, the comoving incident norm and the unweighted identity $\int qq^T ds=I_2-Z(T)^TZ(T)$ at the donor cutoff $T$ using a matrix exponential. It compares the Gram entries, overlaps and switch times to absolute tolerance $10^{-10}$. These are numerical controls, without certified rounding intervals. The [source inventory](RELATED.json) identifies the public notes inspected. Their separate cosmological and astrophysical calculations were not rerun.
