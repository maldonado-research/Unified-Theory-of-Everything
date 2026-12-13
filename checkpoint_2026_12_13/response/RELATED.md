# What can a delayed response supply?

The [HDblast study of 13 December](https://doi.org/10.5281/zenodo.25160852) offers two tests. Its [pressure method][pressure] leads to a [bound on how long the scalar can remain at rest here](PRESSURE.md). Its [work calculation][work] constrains proposals to replace the assumed damping with a physical energy transfer. The numerical work bounds below apply only to those HDblast histories.

## A force budget for memory

HDblast follows a contracting shell with one or two waves and charged fields. In a range of descent slopes, both pulses turn at intermediate damping. At higher damping one pulse fails to reach the crest by the exclusion checkpoint. Among the 60 [enclosure rows][rows], 26 bound turns. Rows can overlap in parameter space. They represent conditional ranges, not independent trials.

On a fixed turning history in that study, let $\alpha$ be the radius divided by its initial value, $w=\alpha^4$, $u$ the scalar speed, $\Gamma$ the constant damping and $T$ the time from contact to the first turn. The added radiation density $r$ requires comoving energy

$$
Q=w(T)r(T)=\int_0^T w\Gamma u^2\,dt .
$$

Suppose a replacement force $-h$ is to provide the same $Q$ through a passive memory with initially zero energy. Assume the memory energy redshifts like radiation and its only input is scalar work. If $S\ge0$ remains in the memory at the turn in the same comoving units, $\int_0^T wuh\,dt=Q+S$. Cauchy–Schwarz then requires

$$
\int_0^T wh^2\,dt \ \ge\ \Gamma Q(1+S/Q)^2,\qquad
\sup |h|\ \ge\ \sqrt{\Gamma Q/T}\,(1+S/Q).
$$

Equality in the first inequality requires $h$ proportional to $u$ almost everywhere in this weighted norm. Energy left in memory raises the required force. A passive response may return energy at some instants and still obey these bounds.

Using the [rounded lower and upper limits][method] row by row gives $Q>0.000322$, $\Gamma Q>0.0002899$ and $\sqrt{\Gamma Q/T}>0.00822$. The direct scalar–wave force in that calculation is below $7\times10^{-10}$ in magnitude. Its absolute work divided by $Q$ is at most $\sup |h|\sqrt{T/(\Gamma Q)}<8.52\times10^{-8}$, even counting energy returned to the field as positive. Hence that channel alone cannot account for the prescribed heat on those histories. Changing the trajectory, pressure, initial energy or drive requires a new comparison. No bound on the heat needed by every bouncing solution follows.

The [rational check](check_work.py) uses the [26-row extract and source hashes](RELATED.json). It checks the arithmetic conditional on the published enclosures and force bound. The [live HDblast page](https://maldonado-research.github.io/HDblast/) matched the [pinned HTML][site] byte for byte at retrieval. The external simulations were not repeated.

## Other checks that transfer

- The [rotating surface oscillator][hrf] separates stored energy from heat and permits negative instantaneous work. With a changing shell radius, include the pressure work for each stored component. In HDblast a [change in the retained waves][modes] can even flip the sign of one channel's work.
- The [AntiMatter transport example][anti] shows why equal positive and negative signals can leave a residual after a delayed response. A rule using only input power discards that sign information. A microscopic current proposal must specify which quantity is sensed.
- The [DMDE conservation comparison][dmde] checks whether the pressure and evolution laws imply the same energy. This motivates checking the shell constraint separately from energy transfers between components.
- The [faster-than-light audit][ftl] assumes a signal rule in two moving frames. A local response time supplies no such propagation rule. Testing signal speeds in the shell requires spatial equations.

[pressure]: https://github.com/maldonado-research/HDblast/blob/fe42cb27dc696b9aee982cb3bd25ce8af0e96b0d/research/HDBLAST_AFTER_CREST_20261213/pressure.md
[work]: https://github.com/maldonado-research/HDblast/blob/fe42cb27dc696b9aee982cb3bd25ce8af0e96b0d/research/HDBLAST_AFTER_CREST_20261213/work.md
[method]: https://github.com/maldonado-research/HDblast/blob/fe42cb27dc696b9aee982cb3bd25ce8af0e96b0d/research/HDBLAST_AFTER_CREST_20261213/inclusion.md
[rows]: https://github.com/maldonado-research/HDblast/blob/fe42cb27dc696b9aee982cb3bd25ce8af0e96b0d/research/HDBLAST_AFTER_CREST_20261213/enclosures.csv
[site]: https://github.com/maldonado-research/HDblast/blob/fe42cb27dc696b9aee982cb3bd25ce8af0e96b0d/site/index.html
[modes]: https://github.com/maldonado-research/HDblast/blob/fe42cb27dc696b9aee982cb3bd25ce8af0e96b0d/research/HDBLAST_SPHERICAL_CURRENTS_20261213/release.md
[hrf]: https://github.com/maldonado-research/black-holes-hrf/blob/503c25f849cb7a837d96a281ba1780f99b6be7e2/research/boundary/MODEL.md
[anti]: https://github.com/maldonado-research/AntiMatter/blob/69c01f5e3fb6567933383cbaca8b1760371c34d8/research/rounds/2026-10-01_transport_gate/README.md
[dmde]: https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/research/rounds/2026-10-02-source-adapter-preflight/conservation/README.md
[ftl]: https://github.com/maldonado-research/faster-than-light/blob/65c0e6b0ac60f20e43e3992584d73d27d77b13c3/README.md
