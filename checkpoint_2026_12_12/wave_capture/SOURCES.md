# When does zero reflection mean capture?

On 12 December 2026, eight focused searches of the Firecrawl paper index returned 84 hits across 77 distinct identifiers. The [search ledger](SOURCES.json) gives the queries, ranked results and ten selected PDF checks. Identifiers can include several versions of one study. Equation numbers refer to the linked arXiv versions. The two November 2026 papers are preprints.

## Count all outgoing waves

[Sweeney, Hsu and Stone](https://arxiv.org/pdf/1909.04017v1), §II A, Eqs. (2)–(3), define reflectionless input by a zero of the **reflection submatrix**. [Guo and Fan](https://arxiv.org/pdf/2410.04565v1), §II, Eqs. (1)–(4), give the absorption matrix $I-t^\dagger t-r^\dagger r$ for steady scattering from one side. If the full scattering matrix is unitary, zero reflected power sends all incident power to the other outputs. In a transient, the wall can store energy. The wave contribution to its energy balance is incoming power minus **all** outgoing powers. A moving wall also does pressure work.

## What a second mode changes

For a linear time-independent single resonance, [Mann, Sounas and Alù](https://arxiv.org/pdf/1804.07420v1), Eqs. (1)–(4f), give

$$
S_{AA}(\omega)=C_{AA}+\frac{d_A k_A}{i(\omega-\omega_0)+\gamma},
\qquad C^T d^*=-k,\qquad k^\dagger k=d^\dagger d.
$$

Here $C$ describes direct scattering, $k$ excitation, $d$ emission and $\gamma$ amplitude decay. In this ansatz, vanishing reflection throughout an open frequency interval forces $C_{AA}=d_A k_A=0$. For nonzero loading $k_A$, the mode must have $d_A=0$. Reciprocity in the usual port convention gives $k=d$ and excludes that solution. This argument uses one simple pole and a constant background. [Tsakmakidis et al.](https://arxiv.org/pdf/1906.05826v3), Fig. 1 and discussion preceding Fig. 2, challenge extrapolating a resonance model to a terminated guide. We use no universal time-bandwidth bound.

[Beutel, Zhou and Fan](https://arxiv.org/pdf/2611.25181v1), §II A, Eqs. (22)–(24) and Case 1, find equal port decay strengths and unit reflection on resonance in the lossless reciprocal two-port case with zero direct reflection. Their §II B, Eqs. (27)–(32) and (37), also gives a check with **two** modes. For symmetric unitary $C=VV^T$, choose $V$ unitary, $D=i\sqrt{2\gamma}V$, $\Gamma=\gamma I$ and $\Omega=\omega_0 I$. Substitution gives

$$
S=C\frac{i(\omega-\omega_0)-\gamma}{i(\omega-\omega_0)+\gamma}.
$$

With $C$ the port swap, this example has zero reflection and unit transmission magnitude at every real frequency in the model. [Ballantine and Ruostekoski](https://arxiv.org/pdf/2611.04538v1), §III C, Eqs. (19)–(21) and Fig. 3(c,d), show how matched even and odd responses cancel backward scattering in an ideal atomic bilayer. These linear examples check the logic of a second mode. They do not establish the nonlinear wall action, channel preparation or gravitational response.

## Bandwidth, capture time and physical thickness

- [Ra’di, Krasnok and Alù](https://arxiv.org/pdf/2002.00487v1), Eqs. (2)–(4), match a single port’s decay rate to the remaining losses at real-frequency critical coupling. An exponentially growing input can instead load a lossless mode transiently. A steady-state reflection zero alone gives no storage lifetime.
- [Wong and Jiang](https://arxiv.org/pdf/2506.01127v2), §III, Eqs. (6)–(12), obtain a maximum captured fraction $1-\exp(-\kappa_{\max}T)$ for an initially empty, lossless, single-pass linear memory with adjustable pulse shape and bounded energy decay rate. [Chatterjee, Soh and Eichenfield](https://arxiv.org/pdf/2011.05667v1), Eqs. (35)–(42), analyze an initial interval of maximum coupling before cancellation in a lossy memory. Applying either model to a displacement-dependent wall requires a separate derivation.
- [Cai and Jia](https://arxiv.org/pdf/2201.04808v1), §II, Eqs. (6a)–(8) and §IV, Eqs. (16a)–(16b), retain propagation phases across an extended coupling region. A finite-thickness version of the wall should compare crossing time with the relaxation time and test the phase change across the pulse bandwidth. These papers supply no measured thickness or decay rate for the wall.
