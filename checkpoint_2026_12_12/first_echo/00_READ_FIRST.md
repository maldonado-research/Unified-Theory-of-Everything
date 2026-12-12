# Does a delayed echo prevent contraction?

**12 December 2026 · Unified Theory of Everything research program · HDblast comparison**

The [previous report](https://doi.org/10.5281/zenodo.25113144) stopped its finite-reservoir calculation at the first echo. In the adjusted model, a signal reflected from an internal distance of 2.5 returns at conformal time 5. We now include the returning energy, the change in gravitational mass and the normal pressure from both directions.

**The shell still contracts under the stated conditions.** Even a coherent reply from the bulk cannot keep it expanding if the radial energy and pressure laws hold, the bulk mass stays nonnegative and the incoming reservoir energy is bounded as specified. Both reference launches satisfy the entry conditions numerically. The result concerns the start of contraction. It says nothing about a later bounce or a singularity.

A separate test identifies the main uncertainty. Change the coefficient of one interaction with the expanding volume by just $10^{-27}$ in the model units, starting at an intentionally chosen large radius. The early history stays identical. Yet expansion now persists and there is too little conformal time for the echo ever to arrive. This example exploits a large hierarchy of scales. It provides no measurement of that coefficient. **Determining the interaction pressure now matters more for this question than choosing the sign of a late reflected wave.**

## What happens to the energy?

The shell has two identical exterior regions on its inner sides. A field on the shell absorbs part of the initial pulse. An internal wave reservoir carries the missed power. A mirror sends some of this energy back to the coupling point. The model routes this return into the gravitational region, where an external source might respond.

| Model quantity | Center launch | Offset launch |
| --- | ---: | ---: |
| Conformal time of first echo | 5 | 5 |
| Estimated conformal time when expansion ends | 6.14384 | 6.11057 |
| Comoving wave energy arriving by that time | 0.018593 | 0.026072 |
| Increase in bulk mass parameter per side if no reply arrives | 0.037186 | 0.052144 |
| Relative increase in bulk mass parameter | 0.396% | 0.555% |

The mass parameter is distinct from the donor's rest energy. The shell has expanded by the time the wave returns. The leading changes in surface energy and gravitational mass cancel in the radius constraint. This leaves a very small change in the timing even though the relative change in the mass parameter can be appreciable.

![A delay of 0.02 with either reply sign gives equal power histories. A positive reply shifts contraction earlier and a negative one shifts it later in both reference cases. The plotted coefficients are multiplied by a large scale.](phase.png)

The example replies probe the boundary equations. They are not inferred from a particular source. The timing changes in this graph are of order $10^{-135}$ to $10^{-134}$ in model conformal time. We compute the scaled effect analytically and integrate the coefficient. Subtracting two simulated times could not resolve it. For one sufficiently deep source the earliest possible reply arrives too late to influence the first contraction.

## How to examine the result

1. [Gravity and causality](GRAVITY.md) derives the local exchange equations, constructs an inward null stream and checks an example travel time.
2. [Proof of contraction with a return](RETURN.md) gives sufficient conditions on the pre-echo history and a nonnegative mass budget. It allows either mirror sign and arbitrary compatible bulk replies.
3. [Timing and phase](RESPONSE.md) separates the small change in the clock from the background evolution. It includes 14 calculations across two launches.
4. [Sensitivity to volume](VOLUME.md) constructs a change of the interaction that prevents the echo. It uses a lower bound on the expansion rate and does not rely on floating-point subtraction of two nearly equal couplings.
5. [HDblast and Zenodo review](ARCHIVE.md) and [primary sources](SOURCES.md) distinguish the external feedback in HDblast from the internal mirror studied here.

## Reproduce the checks

Install the [pinned requirements](../../requirements.txt). From this directory run

~~~sh
python check_identities.py
python response.py
python check_independent.py
~~~

The [symbolic checks](check_identities.py) cover power balance, the two flux signs, differentiated constraint, transport, the volume variation and selected rational bounds. The proofs also use analytic inequalities presented in the notes. The [response calculation](response.py) uses the [previous numerical snapshots](../wave_capture/RESULTS.json), reconstructs the early radiation in conformal time with a matrix exponential for the donor and checks two resolutions against [the stored record](RESPONSE.json). Use the optional output argument to save a new record. The leading bulk mass entry keeps only twice the difference of the integrated conformal powers. It vanishes for equal powers, while the exact mass derivative retains an expansion correction.

The [independent calculation](check_independent.py) evolves donor velocity and mass directly, separates wave energy from heat and uses DOP853 and Radau. At conformal time 2 the two wave energies are about 0.018634 and 0.026118, well below the proof bound of 1. A calculation using the displacement itself in place of its derivative checks the zero-delay coefficients. The two approaches share model assumptions. Numerical input checks do not give interval enclosures. The [figure](figure.py) uses optional Matplotlib 3.10.8.

The main unresolved question is which coupling to the changing volume is physically allowed. A microscopic model should derive the material stress and the frequency response of the reservoir. The theorem assumes radial null stresses, a homogeneous spherical wall and no independent source of bulk energy. The work does not establish that a realistic cosmological field realizes these assumptions, or that the shell scalar is a particle-physics singlet. Stability to spatial disturbances, independent scientific review and empirical tests remain open.

Ricardo Maldonado research program. AI-assisted derivations, numerical checks and drafting. The [input and licensing note](../wave_capture/NUMERICS.md) also applies to the adapted launch calculations here.
