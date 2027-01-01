# When can gravity distinguish two populations with the same stress?

## Closely related work

[Stańczy and Bors, v2, 29 December 2026](https://arxiv.org/pdf/2612.20737v2), ask when gravity can distinguish a collisionless gas and a perfect fluid with identical initial stress. Their Theorem 1 and Eqs. (2), (4) give a delay in the first vanishing of the outgoing expansion for specified data near trapping. The coefficient involves a fourth velocity moment. Theorem 4 compares marginal radii along different observer paths.

The overlap is important. Higher moments can enter the dynamics even when initial stress agrees. Here **both models are collisionless**, the unperturbed spheres are static, and the observable is a quadrupolar tidal difference in vacuum. Their cubic term is in a parameter fixing initial compactness. The cubic term [predicted here](../front/GEOMETRIC.md) is in elapsed time after first arrival for an imposed cubic edge. A change of sign across observer paths and [two reversals across launch radii](../front/SUM_RULES.md) are different statements.

[Gundlach](https://arxiv.org/pdf/1708.07191v1) reduces spherical Einstein–Vlasov perturbations about static spheres to an equation with momentum integrals. Our outgoing gravitational wave requires a nonspherical angular mode. [Andréasson and Martinson](https://arxiv.org/pdf/2612.29428v1) give conditions for static solutions from a variational principle. Their result about selected minimisers does not imply that every distribution with isotropic integrated pressure is energy-only.

## Which equations evolve the matter?

* [Karlovini and Samuelsson](https://arxiv.org/pdf/gr-qc/0703001v1) obtain coupled axial equations for elastic stars. [Rodriguez-Ruiz, Becerra and Lora-Clavijo, Sec. V and Appendix B](https://arxiv.org/pdf/2605.06418v2), discuss matter coupling and a decoupled comparison for anisotropic neutron stars. The latter study uses a fluid displacement and a rule for anisotropy. In our pair, each background has isotropic pressure, and the perturbed shear follows from kinetic transport.
* [Bhowmik, Chowdhury and Chakrabarti, introduction and Sec. V](https://arxiv.org/pdf/2608.07678v2), treat an effective Einstein cluster around a black hole with zero radial pressure. Their axial equation uses the background halo profile. [Destounis](https://arxiv.org/pdf/2612.04500v1) includes a responding anisotropic fluid in slowly rotating halo models. These are useful comparisons for specifying how matter responds to metric perturbations.
* [Harada, Iguchi and Shibata, Secs. III–IV](https://arxiv.org/pdf/gr-qc/0305058v2), evolve odd-parity gravitational waves in stellar collapse, including interior and exterior matching. The static cloud has a different source and surface. The distinction between a freely traveling null perturbation and a prescribed internal preparation is also important. See [Garg and Dodin, Eq. (72)](https://arxiv.org/pdf/2204.09095v1) and the [prior projection calculation](../front/CONTEXT.md).

A useful exact control follows. Suppose both simulations use the same matter response operator built solely from their common geometry and stress. With identical geometric initial data, identical boundary data and unique linear evolution, their difference is zero throughout. Even an accurate vacuum propagator cannot recover kinetic information removed by this substitution.

## Numerical controls

[Rein and Rodewis, Theorem 2.2](https://arxiv.org/pdf/math/0209336v1), give convergence estimates for their spherical particle scheme under regularity hypotheses. Those bounds do not establish convergence for axial waves. [Ames, Andréasson and Rinne, Sec. 3.4 and Eq. (77)](https://arxiv.org/pdf/2010.15771v2), monitor constraint residuals and refine spatial and momentum resolution in axisymmetric Einstein–Vlasov collapse.

[Wu and Most, Appendix A and Fig. 20](https://arxiv.org/pdf/2611.12831v1), vary particle count and grid resolution in a three-dimensional numerical relativity test. Their Monte Carlo sampling error depends on the number of particles per cell. A finer spatial mesh alone can increase this error. For the small difference in this study, [a local variance calculation](SAMPLING.md) illustrates the gain from carrying a signed distribution difference. Its sample counts have no direct interpretation as mesh requirements.

## What transferred from HDblast?

The [return study](https://doi.org/10.5281/zenodo.25862805) separates repeated encounters on a prescribed history from bounds allowing feedback. In one [fixed-history calculation](https://github.com/maldonado-research/HDblast/blob/100239a6a3e8be2f419306d6098339b234df9147/research/HDBLAST_RETURNS_20270101/visits.md), first encounters recover 8.75% of emitted comoving energy as heat and repeated visits give about 10.34%. The [feedback analysis](https://github.com/maldonado-research/HDblast/blob/100239a6a3e8be2f419306d6098339b234df9147/research/HDBLAST_RETURNS_20270101/retention.md) treats changes to the geometry and bath separately. The methodological lesson here is to distinguish the [prescribed pulse test](../front/TRANSPORT.md) from the result of feeding the perturbed stress back into the wave equation. The five-dimensional wall parameters and percentages play no role in our four-dimensional sphere.

## Scope of the search

The [1 January 2027 record](CONTEXT.json) lists 31 targeted full-text literature queries, 310 ranked hits including repeats, 181 distinct arXiv IDs and 26 downloaded PDFs. We cite selected sections or abstracts from 12. This screen cannot establish novelty. Recent manuscripts are compared at the cited versions.

Two public Zenodo creator-name searches agreed on 264 versions across nine concepts. Of those, 254 also matched the ORCID search. The other ten remain name-only matches. Relative to the [previous inventory](../front/CONTEXT.json), additions were the [exterior study](https://doi.org/10.5281/zenodo.25856215) and five HDblast reports on [paired returns](https://doi.org/10.5281/zenodo.25856282), [ignition](https://doi.org/10.5281/zenodo.25857764), [coupling](https://doi.org/10.5281/zenodo.25858975), [thermal fluctuations](https://doi.org/10.5281/zenodo.25860776) and [heat retention](https://doi.org/10.5281/zenodo.25862805). HDblast advanced 14 commits, this repository two, and the other five listed project branches were unchanged. The comparison sampled 16 HDblast texts and five other project introductions. [Offline checks](check_context.py) verify counts and identities in the saved inventory. This was a metadata and selected-text review.
