# Which parts of HDblast carry over to a driven shell?

## The incident power leaves a choice

In [HDblast’s local receiver](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_RESONANT_CAPTURE_20261212/mechanics.md), let $j$ be the signed incident amplitude, $u$ the field velocity and $b$ the coupling. For a single tied endpoint the outgoing amplitude is $bu-j$. A tuned pair of channels with no incoming auxiliary wave sends $j-bu$ down the auxiliary channel instead. The scalar force in both examples is $2bj-b^2u$. The local work balance is

$$
j^2=u(2bj-b^2u)+(j-bu)^2 .
$$

The same scalar force can therefore accompany either a reflected wave or energy retained in a second channel. That distinction changes the gravity between source and shell. In [two additional HDblast cases](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_RETURN_FEEDBACK_20261212/README.md), letting the reflected energy affect the source and the intervening geometry changed a predicted turn into a failed first climb.

The present test assigns incoming power to the shell with no outgoing bulk flux. The incident amplitude drives an internal variable, and the scalar responds through the [material coupling](../compression/RESPONSE.md). The displayed fixed-frame force is a comparison. Adding it to the evolving response would require a new work balance. [HDblast’s two source couplings](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_COHERENT_RETURN_20261212/mechanics.md) also illustrate why knowledge of squared flux alone cannot specify the relative sign of an incident wave and a returning wave.

## Two useful controls

- **Power versus integrated energy.** In the [donor pressure study](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_DONOR_PRESSURE_20261212/README.md), compare a channel whose length tracks the source radius to a fixed-length channel. From the [stored results](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_DONOR_PRESSURE_20261212/results.json) at 8,192 steps with the far end fixed, the final outgoing power rose by 3.243% while total emitted energy rose by 0.000507%. Both runs ended with nonzero power. A prescribed cutoff needs separate justification even if the integrated energies agree closely.
- **A local drive versus a global initial condition.** The [angular reach bound](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_TENSOR_BAND_20261212/causality.md) in HDblast limits propagation from a single launch point to less than 0.00146 radians on the donor by the chosen onset time. This follows by inserting that experiment’s stated clock, radius and metric bounds. The metric bounds were tested on samples. The number applies to that example only. A homogeneous drive assumes coordination across the shell. Earlier correlations or distributed preparation would need a physical explanation.

## Public records reviewed on 12 December 2026

At 14:59 UTC the [Zenodo creator query](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&allversions=true&size=25&sort=mostrecent) returned 145 versions across nine concepts. All 144 IDs in the [07:12 snapshot](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/05b5492254cd8300bc701d702110e58b8e4f7e40/checkpoint_2026_12_12/compression/ARCHIVE.json) retained their concept assignments. The sole addition was the [compression edition](https://doi.org/10.5281/zenodo.25115404). Of the 145 versions, 135 matched the recorded ORCID and ten matched by name alone. The later [transfer calculation](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/f54ddbbd30fa8e718bb586050df879bc0f7fe12c/checkpoint_2026_12_12/compression/TRANSFER.md) is a GitHub supplement to that edition.

The [HDblast site](https://maldonado-research.github.io/HDblast/) still matched its [source](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/site/index.html) and linked the [tensor study](https://doi.org/10.5281/zenodo.25114652). The [latest main commit](https://github.com/maldonado-research/HDblast/commit/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248) remained unchanged. The [inventory](ARCHIVE.json) records version IDs, public repository dates, source hashes and the two numerical checks above. This review covered metadata and selected project material. It did not rerun the HDblast solvers.
