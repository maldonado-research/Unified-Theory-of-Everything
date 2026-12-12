# What changes when a receiver switches?

The [HDblast wave and current study](https://doi.org/10.5281/zenodo.25134675) gives a useful test for any proposed change of material law. At current coefficient 290,000 it keeps the current active for a specified delay, then assumes instant equilibration. The two pulses give these [first-climb outcomes][timing] in model time after the comparison cut.

| Delay | Pulse 0 | Pulse 1 |
|---:|---|---|
| 0.0022500 | Crosses crest | Crosses crest |
| 0.0023125 | Crosses crest | Reverses |
| 0.0023750 | Reverses | Reverses |

The [middle case][split] has a conditional energy proof. The three rows do not establish a unique switching threshold. With continuous current, **none of 30 [instantaneous][cases] or 12 [delayed][runs] cases** both deposited the selected target in the dissipative reservoir by the cut and crossed the crest on the first climb. Regrouping the saved rows at 4,096 and 8,192 steps gave the same counts. These inputs include excited sources and a classical wave seed.

## A local check on a variable response

The [finite response model][response] uses conformal time and constant positive coefficients. If the same equation $\tau J'+J=\nu Y$ is used with differentiable positive $\tau,\nu$, the stored energy obeys
$$
U=\frac{\tau}{2\nu}|J|^2,\qquad
U'=J\cdot Y-\frac{|J|^2}{\nu}
+\frac12\left(\frac{\tau}{\nu}\right)'|J|^2 .
$$
The last term is switching work. A different law evolving $P=\sqrt{\tau/\nu}\,J$ directly by $P'=\sqrt{\nu/\tau}\,Y-P/\tau$ cancels that term in the energy balance for $|P|^2/2$. This algebra leaves the physical cost of controlling the coefficients open.

The [wave calculation][model] averages over rotations. A single pattern can source local shear and spatially varying scalar work. A homogeneous energy balance alone cannot determine propagation speeds. The [new HRF surface calculation][hrf] supplies a second check. For unit incident flux, projecting reflected amplitude $O$ onto measured modes with an orthogonal projector $\Pi$ adds $\|(1-\Pi)O\|^2$ to apparent absorption. Test local passivity, propagation and mode coverage separately. The HRF example uses a synthetic rotating surface.

## Coverage

At 20:22 UTC on 12 December 2026 the [public metadata check](ARCHIVE.json) found 152 Zenodo versions in nine concepts, including 142 ORCID matches and ten name-only matches. Additions to the [previous inventory](../coherent/ARCHIVE.json) were HDblast above, [coherent capture](https://doi.org/10.5281/zenodo.25135184) and a [plant lineage study](https://doi.org/10.5281/zenodo.25135424). The [HDblast site](https://maldonado-research.github.io/HDblast/) matched its pinned source. AntiMatter, DMDE and faster-than-light had unchanged main branches. This review covered public metadata, selected texts and saved tables without rerunning external simulations.

[timing]: https://github.com/maldonado-research/HDblast/blob/907a75d3844060db95f30540b5227a7184ccfa42/research/HDBLAST_WAVE_CURRENT_20261212/study/timing.csv
[split]: https://github.com/maldonado-research/HDblast/blob/907a75d3844060db95f30540b5227a7184ccfa42/research/HDBLAST_WAVE_CURRENT_20261212/study/split.md
[cases]: https://github.com/maldonado-research/HDblast/blob/907a75d3844060db95f30540b5227a7184ccfa42/research/HDBLAST_WAVE_CURRENT_20261212/study/cases.csv
[runs]: https://github.com/maldonado-research/HDblast/blob/907a75d3844060db95f30540b5227a7184ccfa42/research/HDBLAST_WAVE_CURRENT_20261212/study/response.json
[response]: https://github.com/maldonado-research/HDblast/blob/907a75d3844060db95f30540b5227a7184ccfa42/research/HDBLAST_WAVE_CURRENT_20261212/study/response.md
[model]: https://github.com/maldonado-research/HDblast/blob/907a75d3844060db95f30540b5227a7184ccfa42/research/HDBLAST_WAVE_CURRENT_20261212/study/model.md
[hrf]: https://github.com/maldonado-research/black-holes-hrf/blob/503c25f849cb7a837d96a281ba1780f99b6be7e2/research/boundary/MODEL.md
