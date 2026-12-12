# Can the pulse itself prepare a bouncing shell?

**12 December 2026 · Unified Theory of Everything research program · driven material**

**For the material studied here, the answer is no.** The new calculation starts the shell with no material energy. The pulse fills it continuously. For every mixture of the two specified HDblast donor modes with initially zero mode velocities, the shell keeps contracting. This is a result about an effective model with specified energy storage, gravity and no return from the exterior. It does not rule out other bouncing models.

The [previous edition](https://doi.org/10.5281/zenodo.25115404) switched materials after the pulse. The [transfer test](../compression/TRANSFER.md) found that even an arbitrary reset of the memory could not preserve both pressure and scalar force at the tested states. Here we keep the same equations for the material from first light. The constitutive law reproduces the earlier infinitesimal response to a slow drive at rest. It responds too slowly to this pulse to put much energy into the scalar field.

## What happens to the energy?

The material can store energy in three response variables or add it to an internal radiation bath. It cannot withdraw comoving energy from that bath. At the pulse cutoff in 17 numerical tests, the fraction of wall energy **outside** the bath was under 0.000067%. The analytical result is broader. An energy inequality, together with a bound on the moving geometry, excludes a bounce for all mixing angles. This proof does not extrapolate from a sample.

## What if a different material could release that energy?

![Remaining comoving bath energy with a loss rate limited to 2 per model time unit. At time 0.85 even complete subsequent release cannot reverse contraction under the comparison assumptions.](release.png)

With the same launch, fixed bulk mass after the cutoff and the specified acceleration bound, reversal would require losing more than 90% of the bath’s comoving energy. The 17 numerical endpoints give a necessary decrease of about 94.27%. Timing matters even if complete release eventually occurs. These are necessary conditions. No recovery mechanism has been assumed to work.

## Inspect the argument

1. [Drive and energy accounting](MODEL.md) selects the input direction from a family with nonnegative bath production. [First light](VACUUM.md) treats the initial lack of material energy and gives the delayed scalar response.
2. [Geometry](GEOMETRY.md) bounds the donor, receiver, duration and incident energy for every angle. [Contraction proof](BOUND.md) limits the available energy and excludes a bounce. [Recovery conditions](RETURN.md) ask how much and how fast a different material would have to release.
3. [Numerical comparisons](TESTS.md) and [pulse overlap](OVERLAP.md) check the physical and comoving formulations, separate response time from waveform overlap and certify the sign of the source on the original mixing interval.
4. [HDblast and public records](ARCHIVE.md) and [primary literature](SOURCES.md) identify the borrowed inputs and limits. The earlier [input and license note](../wave_capture/NUMERICS.md) applies. The new model changes the receiver, the initial-value problem and the contraction test.

## Reproduce

With the [pinned environment](../../requirements.txt) active, run the following commands in this directory.

~~~sh
python -B check_vacuum.py
python -B check_geometry.py
python -B check_bound.py
python -B check_return.py
python -B drive.py
python -B drive_independent.py
python -B overlap.py
~~~

Keep assertions enabled. The two producers compare against [DRIVE.json](DRIVE.json) and [OVERLAP.json](OVERLAP.json). Use their optional `--output PATH` argument to save separate runs. [The chart](figure.py) uses optional Matplotlib 3.10.8. Scripts check algebra, constants and numerical consequences. The proofs require the reasoning in the notes.

**Next physical question.** Can a reversible receiver keep a coherent portion of the pulse accessible from the start while preserving the energy budget and a finite signal speed? Such a model needs a source of the signed phase, pressure and force derived together, and a treatment of spatial perturbations at the vacuum boundary. The present result supplies no empirical confirmation of unification or a cosmic bounce.

Ricardo Maldonado research program. AI-assisted calculations, verification and drafting. Independent scientific review remains open.
