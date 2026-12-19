# Can a gravitational wave reveal how matter compresses?

Ricardo Maldonado · 19 December 2026 · [Zenodo edition](https://doi.org/10.5281/zenodo.25401842) · [Interactive comparison](https://maldonado-research.github.io/projects/unified-theory-of-everything/#scalar-response)

Two clouds can carry the same mass and respond identically to a [tensor wave](../../checkpoint_2026_12_18/medium/SCALAR.md). Would a different gravitational perturbation tell them apart? In a five-dimensional model a scalar-type wave squeezes the material. A change in pressure then changes the gravitational field, and a distant moving surface expands slightly differently.

**The initial compression matters enormously.** In the middle profile the peak difference is about $4.73\times10^{-11}$ with fixed material labels. If the material starts with zero angular compression and zero compression rate, the peak drops to $2.92\times10^{-21}$. The two panels use different vertical scales. Each curve compares two pressure slopes under the same launch conditions. Values are linear response coefficients per unit mass parameter, relative to a reference expansion in model units.

![Three profiles give different expansion histories for two initial states. The dotted lines select three late readings in each case.](compression.png)

**When to read the receiver.** Suppose the mass profiles and preparation are known and each of three overlapping populations contains an unknown fraction of the stiffer material. Under a uniform bound on each measurement error, [three selected readings](DESIGN.md) achieve the best possible worst-case accuracy of all 321 archived readings. The proof also shows why a tiny error can spoil the reconstruction. A synthetic mixture tested on a different grid checks the calculation. No astronomical data enter this result.

## Follow the calculation

1. [Common initial data and the limits of stability](EDGE.md) separate a cloud of independent layers from an elastic model with radial stiffness.
2. [Einstein equations](EINSTEIN.md) give the gravitational source. [The forward calculation](SIGNAL.md) evolves the layer motions and their field. [The receiver calculation](RESPONSE.md) carries it through falling dust to an expansion measured at equal proper times.
3. [The inverse calculation](INVERSE.md) explains the different arrival powers and checks the incoming field by a second method. [Silent sources](SILENT.md) exhibit an ambiguity outside the assumed material class.
4. [HDblast and related projects](RELATED.md) give a separate test of rapidly growing ripples on an ideal static shell. [Literature and conventions](SOURCES.md) identify external results and where the assumptions differ.

[Data](response.csv) · [Reproduction instructions](../../docs/VERIFICATION.md#scalar-response-edition) · [Verification record](../../verification/SCALAR_MATTER_REPLAY_LINUX.json)

This AI-assisted theoretical study isolates the term linear in both cloud mass and wave amplitude at angular degree 20 over a short interval. Finite mass, physical preparation, high-frequency stability and detection remain open. A useful next test is to launch the wave into an initially quiet cloud and infer both preparation and stiffness from more than one probe. These calculations do not establish a unified theory or a new law of nature.
