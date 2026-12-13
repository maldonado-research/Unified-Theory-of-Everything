# What a delayed response changes

Three physically distinct mechanisms can share an exponential time scale. A filter can delay a force coefficient, a bath can exert friction through a memory kernel, and a fluctuating medium can produce correlated noise. Only the first is built into the deterministic transfer law. The [thermal benchmark](NOISE.md) tests one possible noisy controller separately.

## A check on the accumulated rotation

[Juchem and Loccufier, equations (2)–(3)](https://arxiv.org/pdf/2602.09144v2) use a constant skew-symmetric velocity coupling to exchange energy between two oscillators. Its contribution to the total power vanishes. In the shell, the corresponding cancellation $x(-Bu)+u(Bx)=0$ holds at every instant even if $B$ changes. That alone does not determine which subsystem ends up with the energy.

Here is a diagnostic for the two [full response laws](THERMO.md). Write $y=(x,u)^T$, $J(x,u)^T=(-u,x)^T$, $R(\alpha)=\exp(\alpha J)$ and $\dot y=BJy+f$, where $f$ collects all other terms. With $\tau$ constant, $\tau\dot B=b-B-2\sigma\tau HB$, and $z=R(\tau B)y$,

$$
\dot z=(b-2\sigma\tau HB)Jz+R(\tau B)f,\qquad
\int_{t_i}^{t_f}a^{2\sigma}(B-b)\,dt=-\tau[a^{2\sigma}B]_{t_i}^{t_f}.
$$

These follow by differentiating the rotation and using the integrating factor $a^{2\sigma}$. [The symbolic checker](check_noise.py) tests both. For the physical coefficient ($\sigma=0$), pure exchange at a fixed prescribed target history gives the same accumulated angle as instantaneous response if $B$ has equal endpoint values. A positive pulse may require taking the final time to infinity to include its entire tail. For the density-scaled choice ($\sigma=1$) it is the **weighted** integral that has this property. In the actual shell, the target itself depends on field motion, the other forces move the state, and the climb has a finite deadline. The field integral that sets the main profile is also distinct from the time integral above.

## Constraints from fluid and field theory

- [Stephanov and Yin, equations (1), (7d), (11) and (15)](https://arxiv.org/pdf/1712.10305v1) give a nonconserved slow mode an entropy conjugate, a response to compression and a relaxation law. Pressure is constrained by those choices. A proper-time relaxation equation at fixed volume cannot by itself select the pressure of the expanding shell.
- [Dejrah and Ghoshal, equations (3.13)–(3.14)](https://arxiv.org/pdf/2609.35756v1) estimate the quadratic free-energy cost of plasma response variables in a 2026 warm-inflation preprint. They restrict the estimate to small biases. A quadratic term for the shell is an assumed energy with its own stiffness. The plasma susceptibility cannot be imported as its value.
- [Laine and Procacci, equations (3.4)–(3.7)](https://arxiv.org/pdf/2102.09913v2) derive an integral over the past field using a retarded bath correlator and discuss the need for local counterterms. To derive the shell law microscopically one would need a response function for the coupled material and a frequency range over which a single relaxation pole is accurate.
- [Kulkarni and Sorbo, equation (4.11) and Figure 1](https://arxiv.org/pdf/2608.29244v2) analyze the poles of a scalar and gauge-field system and find both stable and unstable regions of strong backreaction. A damped controller driven in isolation can still be part of unstable feedback. Their axion background differs from the shell and supplies no numerical threshold here.
- [Serantes, December 2026 preprint, equations (7.6)–(7.10)](https://arxiv.org/pdf/2612.02945v1) discusses a Maxwell–Cattaneo diffusion current with front speed $\sqrt{\mathcal D/\tau}$, where $\mathcal D$ is diffusivity. A local material variable relaxing to a target with no spatial gradient has no such diffusion current. Importing $\mathcal D\le\tau$ would give a spurious bound on the shell. Its propagation speeds must come from the full coupled equations.

## Noise and work

[Duong and Shang, equations (2)–(3) and (8)–(11)](https://arxiv.org/pdf/2109.07879v2) realize a sum of exponential friction kernels with auxiliary variables and corresponding thermal noise. The force feeds back on the velocity that generated it. [Gangopadhyay and Kumar, equations (15)–(18)](https://arxiv.org/pdf/2603.11629v2) study exponentially correlated forcing in an inflaton perturbation equation. In the present deterministic model the filtered quantity instead multiplies a skew exchange. Neither example specifies its noise temperature.

[Aurell, equations (31)–(32) and (43)–(44)](https://arxiv.org/pdf/1705.07811v1) includes work from varying the coupling to a bath of harmonic oscillators. [Schmiedl and Seifert, equations (1)–(6)](https://arxiv.org/pdf/cond-mat/0701554v1) express work in a moving harmonic trap in terms of the mean path and endpoint terms. Our [rotation calculation](NOISE.md) uses that latter model and counts both endpoint jumps. It bounds the cost in an externally actuated calibration experiment. The homogeneous shell would need its own source of work and a specification of the fluctuating degrees of freedom.

## Search scope

On 13 December 2026, 26 bounded Firecrawl paper-index searches returned 260 entries and 197 distinct identifiers. Eight queries used a 2026 date filter. [The record](SOURCES.json) gives the queries, ordered identifiers and hashes for 22 versioned arXiv PDFs retrieved for selective review. Ten are cited here, including the moving-trap paper found by tracing a reference. Entries can include unrelated hits and multiple descriptions of one study. This review establishes neither completeness nor priority.
