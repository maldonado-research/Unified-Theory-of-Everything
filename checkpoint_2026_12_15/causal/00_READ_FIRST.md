# Can an incoming gravitational wave hide the shell's response?

**Only up to a point for the specified trigger.** After illumination, different parts of the model shell can have the same energy and stress but different numbers of material markers. In the original launch, those differences change when the material begins transferring energy to a scalar field. Could a gravitational disturbance cancel the resulting spatial difference in the rate of expansion?

In one linear angular mode, a specified history of that rate determines the incoming scalar wave on a light ray, given the matter and background. With the adopted piecewise cubic trigger, exact cancellation through saturation requires a jump in the wave's second derivative. For degrees 2 through 48, if a twice continuously differentiable profile hides the response until saturation, the signal must then reappear. Its leading term is positive and cubic in time since saturation, per unit positive initial marker coefficient. The sign refers to a change in expansion rate. A shrinking region can still be shrinking.

![After the trigger saturates, an expansion difference returns at cubic order for one chosen continuation.](signal.png)

The curve uses degree 20 and an exponential material response. The proof also covers the stated finite spectra. This tests a model of a closed three-dimensional shell in five-dimensional gravity. The trigger's smoothness is essential. [Smoothing the trigger](GATE.md) removes the obstruction on the early vacuum triangle. With freely specified waves the required third derivative then grows inversely with the smoothing width.

## From the incoming wave to expansion

* [Inverse calculation](INVERSE.md) gives the reconstruction and identifies which derivative on the light ray fixes the initial scalar tide in the earlier [local example](../reach/MARKER.md). A quiet initial ray sets that tide to zero at linear order.
* [Saturation proof](JOINS.md) gives the jump and the forced return of the rate contrast. [Approximation limits](SMOOTH.md) show why almost perfect cancellation is possible. At fixed degree the best uniform residual scales as the inverse cube of a large bound on the third derivative of the profile.
* [Forward tests](NUMERICS.md) reproduce the leading rise for a selected continuation. In a separate 16,384-oscillator calculation, replaying the piecewise inverse leaves a residual about 0.0098% of the quiet peak on the finest grid. The required disturbance is large per unit marker contrast and cannot be extrapolated to percent-level inputs.
* [Propagation and first return](FRONT.md) show that the leading correction from the pressureless donor opposes the initial response. It arrives too late to hide the onset. Its full effect at a later turn needs the whole evolution.

## Can the original pulse reach the earlier local example?

There is a mismatch in the spherical mass parameter. The previous example approaches 9.50647, while the earlier launch supplies 9.391–9.402. [Retuning the density](MASS.md) matches the mass and total marker count. A work bound still excludes that homogeneous trajectory under the stated field limits. An [energy adjustment](FILL.md) and [imposed waiting period](WAIT.md) can even preserve the starting stores on individual worldlines. This requires an external field history and chosen clocks.

For the nonuniform problem we give [sufficient bounds](POLE.md) on spatial and gravitational effects along a trajectory. Under these assumptions contraction through time 2.1 gives way to expansion by time 5. [A second test](FORCE.md) constrains the density curvature needed for a local maximum at a pole. Whether the freely propagating waves satisfy the assumptions remains the central open test.

## Information a measurement could miss

* [Curvature example](OBSERVER.md) constructs two local geometries with the same algebraic curvature scalars everywhere on the initial shell and opposite motion at one point. Derivatives distinguish them.
* [Angular resolution](RESOLUTION.md) tests what a finite list of angular averages can establish. [HDblast and related work](RELATED.md) explains the source of the measurement question.
* [Prior literature](SOURCES.md) includes earlier retarded brane calculations and examples of spatially different bounces. [Reproduction](../../docs/VERIFICATION.md) records the test scope and the earlier benchmark metadata issue.

The derivations, code and writing are AI-assisted. A global solution for a realistic source, independent scientific review and empirical tests remain open. No physical unification or observational signal has been established.
