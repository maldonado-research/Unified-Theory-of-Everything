# Can a disturbance outrun light on the model shell?

**12 December 2026 · Unified Theory of Everything research program · compression and the bounce**

The [previous study](https://doi.org/10.5281/zenodo.25114856) checked motion along a shell without compression. Both internal wave channels moved with the same material, and the combined inertia was positive on the positive-time samples. That left an important question. If a small region is squeezed, how soon can a distant region respond?

**The ideal outgoing law fails a finite-speed test.** Before an echo, eliminating the endpoint waves produces a pressure proportional to the local rate of compression. The resulting diffusion term can communicate a disturbance outside any finite cone if the equations are extended to arbitrarily short distances. The proof uses compatible local forcing on a prescribed moving sphere. It diagnoses the idealization. It does not predict a faster-than-light signal in nature.

**A different law passes a local speed test.** We constructed a material model with three internal variables and an energy budget. It matches the earlier infinitesimal zero-frequency pressure and friction coefficients at rest. The squared compression speed is between 0.20 and 0.47 in units with light speed one, on smooth branches with positive material energy in the stated domain. The replacement has no mirror. Changing the equations changes the physics.

![For the same 28 preparations, zero showed a bounce at transfer time 1, twelve at time 2 and all 28 at time 2.5. Every bounce ended in contraction.](timing.png)

**The bounce depends on how and when the carrier is prepared.** With the new equations applied at the end of illumination, none of the 12 earlier bounces survived in the 17-case control. The separate 84-run test above kept the earlier heat law for a chosen time before changing models. There is no physical prescription yet for making that change. The test demonstrates sensitivity to assumptions. It does not select the history of a real shell.

## Inspect the reasoning

- [Equations for the earlier material](EQUATIONS.md) include both internal wave channels, the scalar and the momentum equation.
- [Finite-speed obstruction on the moving sphere](FRONT.md) and [independent static example](TUBE.md) distinguish attenuation from propagation of a localized signal.
- [Finite harmonic correction](CORRECTION.md) explains why the asymptotic rate can be a poor approximation at degree 1,024.
- [Local finite-response alternative](RESPONSE.md) gives a conditional speed bound, a minimality result in a specified class and a symmetrizer. [Energy at fixed radius](STATIC.md) gives a nonlinear bound while solutions remain smooth.
- [Test designs and results](TESTS.md) separate the original propagation problem from the replacement model. The two numerical records are [harmonics](MODES.json) and [finite response](FINITE.json).
- [HDblast comparison and public inventory](ARCHIVE.md) and [sources](SOURCES.md) cover the donor tensor calculations, fluid response, wave propagation and limitations.

## Reproduce

Use the [pinned environment](../../requirements.txt). From this directory, with Python assertions enabled, run

~~~sh
python check_front.py
python check_response.py
python modes.py
python harmonic_independent.py
python finite.py
python finite_independent.py
~~~

The producer scripts compare to the two stored results by default. Each accepts `--output PATH` to write a fresh record. [The chart](figure.py) uses optional Matplotlib 3.10.8. The [input and licensing note](../wave_capture/NUMERICS.md) applies to the inherited HDblast calculations. The new scripts change the perturbation, constitutive law, initial states and stopping tests.

The next test is to derive how the incoming pulse populates the local variables while keeping a consistent stress and causal response through the drive. The model also needs a physical material scale, coupled spacetime perturbations, tests of smooth evolution and independent scientific review. None of these results demonstrates unification or an observed cosmological bounce.

Ricardo Maldonado research program. AI-assisted derivations, verification and drafting.
