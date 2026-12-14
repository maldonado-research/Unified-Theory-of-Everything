# Tensor waves through a bounce and the first energy return

**14 December 2026 · Ricardo Maldonado · Conditional results in a closed-shell model**

The [previous study](../../checkpoint_2026_12_13/bath/00_READ_FIRST.md) proved a first bounce for a spherical shell exchanging energy with internal oscillators. That left two questions. Does expansion survive when the oscillators start giving energy back? Can gravitational waves grow on this moving background?

**The shell keeps expanding through the first return. Some waves can gain energy, with a finite upper bound.** The timing of a wave matters. The gravitational calculation includes the motion of the donor that delivered the pulse. It assumes the donor then behaves as pressureless dust. A different continuation requires its own interface calculation.

![Two ray paths and the energy at the first minimum as a function of launch timing](packets.png)

The left panel follows two narrow waves initially inside the donor. The green one returns inside. The orange one is still between the shells when the receiving shell reaches its minimum. The right panel compares the energies at that instant for different outward crossing times. Its three curves use a single representative exponential-response background. [Timing, clocks and limitations](PACKETS.md)

## What the bounds establish

* **An actual energy return.** With the prescribed spectrum of at least 16,384 oscillators, every mixture of the two specified incoming modes with zero initial velocities keeps expanding for at least 5.5 wall time units after its first minimum. In the conformal time window 5.9 to 6.056 from cutoff, the energy returned during negative-power intervals exceeds $1.8\times10^{-7}$ in comoving units. This is a lower bound on gross return. [Expansion proof](ECHO.md) · [Work inequality](RETURN_WORK.md)
* **Linear gravitational waves.** In the dust continuation, the tensor energy **between** the shells stays below 1.279 times the **total initial** wave energy through the first minimum. The bound is 4.053 through the longer expansion interval. These factors cover every tensor harmonic. Squared wall amplitude also has an explicit bound. The argument matches the energy flux across a moving donor with different clocks on its two sides. [Junction equations](JUNCTION.md) · [Exterior energy](ENERGY.md) · [Transmission and wall bounds](DUST.md)
* **Gain and loss are both possible.** For every admitted launch and fixed tensor degree, sufficiently narrow initial packets exist that gain over 2.3% in the sum of static energies by the first minimum. Others lose over 0.9%. The latter example compares different static clocks. The gain example starts and ends in the interior. These are distinct energy comparisons from the annulus bound. [Construction](DIAGNOSTIC.md) · [Numerical checks](PACKETS.md)
* **A causal deadline.** Signals the receiver sends at or after 0.79 wall time units from cutoff, up to its minimum, cannot catch the donor outside the horizon. The minimum itself requires more than 1.97 units. An echo from the internal oscillators can therefore occur long after new signals can reach the donor. [Proof and 13 launch histories](PATHS.md)
* **A measurement test.** Pure quadrupoles can have identical intensity everywhere and different polarizations. Two sites are insufficient in general. Three specified sites, each measuring the five signed tensor components at the same time, suffice in the idealized problem. [Angular calculation and project comparisons](RELATED.md)

## Reproduction and scope

Use the [root verification instructions](../../docs/VERIFICATION.md) and pinned dependencies. The [207-stage record](../../verification/TENSOR_REPLAY_LINUX.json) includes the payload check, 197 inherited scripts and nine new checks. The [figure](figure.py) separately uses Matplotlib. The arithmetic checks accompany analytic proofs. They are not formal verification of every inference.

The [literature review](SOURCES.md) identifies the known perturbation equations and compares the assumptions of related studies. The [Zenodo inventory](INVENTORY.json) covers 174 public versions across nine concepts at search time, including 164 matches to the creator name and ORCID. Ten records match only by name. Selected papers, project notes and equations were examined in detail.

These are AI-assisted calculations on an assumed model. The tensor estimate is conditional on regular linear solutions, specified initial data and no imposed anisotropic stress. Tensor waves require perturbation data of their own. A perfectly spherical pulse alone produces no such wave. The bound leaves scalar and vector perturbations, loss of spherical symmetry at nonlinear order, backreaction, the spectrum's microscopic origin and the late fate of the shell open. A decisive next test is to let the shell displacement and the scalar perturbation of the bulk metric respond to material density fluctuations. No observed cosmological event or unification is inferred.
