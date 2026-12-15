# What comes back from the falling shell?

**The leading wave passes through the dust. A weaker signal returns.** The model has an inner shell that emits a spherical pulse and an outer shell that receives it. After emission we let the inner shell fall as pressureless dust. A small pre-existing pattern in the receiving material launches a gravitational wave when the material starts releasing stored energy. We followed the wave through both vacuum regions and both shells until the receiving shell reached its first minimum.

In four linear examples, restoring the moving donor reduced the magnitude of the receiver's acceleration response by **about 2 to 9 parts per million** compared with continued vacuum. The change depends on angular scale and on what we measure. For the material density response at degree 20, the magnitude instead increased by about 82 parts per million. These comparisons concern the response to the initial pattern. They give no evidence for an observed cosmic bounce or for a unified theory.

## A sequence that can be checked

| Event | First response to the marker | Calculation |
|---|---|---|
| The receiving material activates | Pressure at order 5, comoving density at 7 and the emitted disturbance in the master field at 8 | [Pulse](../pulse/MARKER.md) · [Python controls](../pulse/PYTHON.md) |
| The wave meets the dust | Its spatial metric potential changes at order 8, the reflected field at 9 and comoving dust density at 10 | [Two-sided junction](DONOR.md) · [Dust density](DUST_RESPONSE.md) |
| The return reaches the receiver | Relative to the vacuum continuation, the comoving potential changes at order 9 and comoving density and pressure at 11 | [Clock conversion and density equation](RECEPTION.md) |
| The receiver turns | The total response includes scattering and feedback throughout the evolution | [Numerical comparison](NUMERICS.md) · [All 24 runs](RETURN.json) |

An order is the power of the short time elapsed **since that front arrived**, measured on the relevant surface. These powers do not compare peak amplitudes. The central example gives a round trip of about 0.00251343 model time units for the first perturbation. The signal arrives after the main transfer ends.

## Can the wave tell us what the dust is doing?

The [first two reflection coefficients](SYMBOL.md) distinguish scalar and tensor waves at the second coefficient after subtracting the corresponding continued vacuum. With ideal local data the [tensor method](INVERSION.md) recovers the donor parameters from two angular degrees and a shared leading coefficient. A separate [five-degree scalar method](FIVE.md) works even with an unknown shared gain and offset. Both methods require measurements at the donor. The scalar inversion is especially sensitive to small errors in estimating the dust mass. A sixth degree can test its prediction independently.

## Assumptions, checks and open questions

- The [causal region](GEOMETRY.md) excludes a return from the center by the first turn. There are [at most 19 complete round trips](TRIPS.md) along one causal chain. This is an upper bound on journeys, not a count of peaks.
- The [bulk energy estimate](ENERGY.md) includes moving boundary terms. A [finite-time argument](ESTIMATE.md) gives existence, uniqueness and continuous dependence for the linear system at fixed angular degree under the stated compatibility conditions. Neither argument proves nonlinear stability.
- See [the literature comparison](SOURCES.md), [HDblast and related projects](RELATED.md) and the [verification procedure](../../docs/VERIFICATION.md). The computations use the [pinned Python environment](../../requirements.txt). All new Python tests run in `python verify.py --full` from the root.
- The marker is supplied at the start. The numerical runs assume a quiet donor and interior, and an exponential response at rate 100. The next physical test is to repeat the calculation with the finite oscillator reservoir and to bound nonlinear corrections before inferring a local reversal. The inverse problem from receiver data remains open.

AI-assisted derivations, computation and drafting. Independent scientific review remains open.
