# Can a spherical pulse create a local contraction?

**The original two-mode pulse alone supplies no angular pattern.** Both modes vary in time and illuminate the shell uniformly. A small pre-existing variation in how the material counts particles is enough to produce density differences during release. Whether a finite variation can cause a local contraction is open.

This working supplement to [the archived local bounce study](https://doi.org/10.5281/zenodo.25216929) distinguishes three questions.

| Question | Result | Where to check |
|---|---|---|
| Can we change the power with angle in the same geometry? | Giving the mass angular dependence alone violates the null energy condition. Even a dipole allowed by the aligned radiation geometry conflicts with this receiver's flow and stress assumptions. | [Source and junction calculation](SYMMETRY.md) |
| Can the receiver reveal a pattern? | Yes. A variation in its initially stress-free marker changes the trigger time. Pressure first responds at order five in elapsed time, the comoving density at order seven. All four numerical examples show a response before a return signal can arrive. | [Timing and onset](MARKER.md) · [Four examples](TRANSFER.md) |
| How fine must a prepared density dip be? | At a log amplitude budget of 1/220 every mixture through degree 6 keeps a local minimum everywhere. Degrees 10 and 12 combined already allow a local maximum. We calculate the most adverse profile at each cutoff, including fixed particle count. | [Exact minimization](RELATED.md) |

## Why the earlier example is difficult to prepare

The precise [degree 20 example](../scalar/THRESHOLD.md) holds the internal oscillator pairs and material labels fixed at the turn. The new marker mechanism leaves a nonuniform radiation label. With more general starting data, even the oscillator pairs alone encode constraints on the history.

- [Exact oscillator match](REACH.md) gives a necessary rate of change of the driving history and shows why numerical inversion is extremely sensitive to errors.
- [Local dynamics](RATE.md) converts that requirement into bounds on spatial forcing or expansion under specified regularity and duration assumptions.
- [Approximate match](ROBUST.md) gives a weaker discrepancy bound under stronger smoothness assumptions using a separate filter.
- [Literature and related research](SOURCES.md) explains which aspects of HDblast and the gravity and Fourier literature transfer.

## Reproduction

With a recent Node.js version, run the two dependency-free scripts in this folder.

```sh
node bounds.mjs
node transfer.mjs
```

The [arithmetic checks](bounds.mjs) test the trigger, a conservative travel margin, angular inequalities and moment estimates. The [wave solver](transfer.mjs) runs four angular patterns on two grids and compares six outputs with reference data. [Saved output](transfer.json) was generated with V8. The scripts test particular calculations. They do not verify every step of the analytic arguments. The repository's 218-stage Python receipt applies to the preceding edition. These supplementary tests are separate.

**What remains open.** The marker is supplied as initial data. The post-release wave calculation uses the exponential comparison with a quiet vacuum continuation in place of the later response of the donor. The exact threshold and history theorems use finite oscillators. The next test is to solve the scalar matching at the moving donor, evolve its returning wave and the finite oscillator response, and check the local volume sign without linear extrapolation. No cosmic bounce, empirical unification or priority claim follows. AI-assisted calculations and drafting. Independent scientific review remains open.
