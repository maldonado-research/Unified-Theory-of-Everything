# Reproducing the focused research package

## Environment

The publication checks use Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0 and mpmath 1.3.0. Install the root `requirements.txt` in a fresh virtual environment. The extended wall-fermion calculation builds a small C++17 program in a temporary directory during replay. The publication run uses g++. The checkpoint's original dependency pins are retained as historical source metadata; they are not the environment used for this GitHub replay. Matplotlib is only needed to regenerate plots and is not required by the focused verification commands.

## Commands

```sh
python verify.py
python verify.py --full
```

The runner verifies the repository payload manifest, copies the scientific package into a temporary directory, verifies the baseline's original manifest, and executes:

1. N00AK-r1 tree and conditional checks in normal Python: 700 tree cases, 500 conditional cases and frozen controls.
2. N00AK-r1 optimized replay and deterministic semantic comparison. Its checks use explicit exceptions and stay active under optimization.
3. Routed ultraviolet seed: 815 exact rational controls.
4. Separate tensor-routing comparison.
5. Exact rational nonzero weak-pulse bound.
6. Scalar continuum and pole-bound controls.
7. Local Green representative, sourced sterile tower and transverse gauge-ambiguity controls: 605 exact checks.
8. Sourced sterile contact and complex-flavor Schur-invariance controls: 640 exact checks.
9. One-hypercharge-leg seed residues, Ward contraction and nonzero transverse remainder.
10. Separately authored large-momentum angular reduction of both gauge attachments, including altered-formula controls.
11. Literal-action phases, charge conjugation, seed normalization and counterterm signs: 891 controls.
12. Local transverse operators and sourced contacts: 158 checks and 13 deliberate-error controls.
13. Exact polynomial Ward-kernel classification: 19 coefficients, rank 14 and transverse dimension five.
14. Seven two-hypercharge-leg diagrams from exact Feynman-simplex moments: 2232 checks, including every local polynomial coefficient and 60 mutation rejections.
15. Independently authored angular extraction of those seven diagrams: 2483 checks, both Ward descents, Bose symmetry and six mutation classes.
16. Exact unintegrated two-B vertices, charge-conjugated chains, phases and Ward shift identities: 338 positive checks and eight mutation classes at 24 rational points.
17. One-W weak-index contractions and actual crossed-triangle integrations: 695 checks at 24 generic rational points.
18. Independent one-W angular integration and exhaustive local-polynomial coefficient controls: 1461 checks, including neutral-photon, Z and charged projections.
19. Combined hypercharge source packet: 142 exact identities, including eight full off-shell residual trials with independent sources, and 20 rejected mutations. This stage requires SymPy.
20. Indexed field substitutions realizing that selected residual certificate: 192 exact checks and 14 rejected mistakes, including integrated adjoints, source signs, Majorana reality, six direct sterile-residual Fourier reconstructions and constant-background checks.
21. Separately implemented action audit using exterior Grassmann algebra: 33 exact checks and 21 rejected mistakes. This audits action-map lemmas rather than recomputing the complete prior certificate.
22. Actual neutral quadratic projection and canonical mass/source transport: 82 exact checks and 24 rejected mistakes, with doubled/squared pole kernels, external response and rank-safe Schur domains.
23. Explicit dimension-six normalization × dimension-five sterile-scalar benchmark: 124 controls including 21 rejected omissions/adjoint errors. Its optional input coefficients are not generated seed-loop results.
24. Separate component Grassmann closure review: seven controls, including the Majorana factor, a nonzero contact with singular mass, an incorrect-dagger rejection and local spectral normalization.
25. Ordered two-W/mixed-BW residues from seven matter diagrams: 7,168 controls, separating 2,304 inherited reproductions, 4,768 other positive controls and 96 mutation rejections; 256 exhaustive coefficients and 12 generic points.
26. Separate two-gauge angular integration: 4,285 controls covering literal weak indices, all generator pairs, exhaustive coefficients and both non-Abelian Ward contractions.
27. Independently differentiated matrix action and two-/three-gauge Ward recursion: 642 controls including 56 rejected nonlinear-sign/order/omission errors.
28. Actual 33-diagram three-gauge UV integration: 5,805 total controls, including seven mutation rejections, all 64 polarization coefficients and a direct neutral charged-weak projection.
29. Independent exact 24-cell cubature integration: 10,407 low-level and coefficient controls, literal color contractions, six free words and deliberate sign/order omissions.
30. Reproducible cross-route comparison of all 2,112 individual graph/basis values and 64 complete color/Clifford tensors. The comparison imports both adjacent core routes; each core integration remains standalone.
31. Matrix electroweak source reduction and indexed field changes: 1,410 positive exact controls and 20 rejected mistakes, including covariant Bianchi/IBP, gauge-action variations, complete selected residuals, adjoint weak shifts and source ordering.
32. Independent non-Abelian action/Grassmann audit: 122 exact controls and 81 negative controls, including a surviving one-flavor charged source and combined weak/flavor exchange.
33. Ordered fermion/scalar weak-current contractions and exact neutral/charged gauge-coordinate projections: 61 positive controls and 20 rejected mistakes.
34. Local differential normalization of the actual six-placement packet: 85 positive controls and 33 rejected mistakes, including the explicit interacting remainder, differentiated composite adjoints and induced mass/source/current transport on three nonconstant backgrounds.

35. Active/retained-mass tensor invariant spaces, chiral dual relation, Grassmann ranks and exact source maps: 166 positive checks and eight rejected mistakes.
36. Independent tensor invariant/nullspace and full polynomial quotient: 80 exact controls and 25 negative controls, including unrestricted source-image and neutral/charged projections.
37. Current-sector full weak/Lorentz invariant spaces, identical-lepton flavor Fierz quotient and spectator maps: 427 positive checks and 112 rejected mistakes.
38. Independent current exterior expansion and constructive nonsingular minors: 23,544 positive comparisons and 66 rejected mistakes. Of those positive comparisons, 23,328 are entries of explicit rank matrices, not separate physical calculations.
39. Symmetric-seed image, supported symmetric-channel reconstruction and sharp relative source bound: 908 positive controls and ten rejected mistakes, with 45 exact singular/degenerate spectra and complex-unitary rotations.

40. Explicit all-field source-to-normalizing bridge and actual off-shell neutral action substitution: 55 positive checks and 31 rejected mistakes, including the scalar-potential Hessian and probe-source transport.
41. Independent neutral Grassmann action comparison: 59 exact checks and 18 rejected mistakes, including non-diagonal real masses and the stationary scalar control.
42. Scalar gauge-current invariant spaces, IBP/complete fermion divergence, interaction-source reduction and additional local field map: 75 positive exact controls and 12 rejected mistakes.
43. Independent scalar invariant/component, sourced-divergence and Yukawa/Majorana audit: 76 positive comparisons and 20 rejected mistakes.
44. Charged-lepton/quark spectator Yukawa transport, actual scalar/lepton substitutions, source contraction and bridge cancellation: 54 positive checks and 33 rejected mistakes.

45. Curvature derivative-placement invariant space, chiral strength image, complete row/source transport and correlated packet coefficients: 320 positive controls and 12 rejected mistakes.
46. Independent full Lorentz/weak invariant and component/source audit: 1,535 positive comparisons and 24 adverse controls. Many comparisons are invariant-system rows; they distinguish the two-channel chiral projector from the one-per-source tied coefficient image and are not separate physical calculations.
47. Complete declared neutrino-source active projection, actual source-map Yukawa transport, Standard Model spectator remainder, literal action factors and noncommuting projection/EOM map: 48 positive controls and 19 rejected mistakes.
48. Independent active Fourier/Grassmann projection and source certificate: 56 exact checks and 15 rejected mistakes, with varying scalars and full weak/flavor exchange.
49. Complex symmetric Majorana mass recurrences, integrated source-map rows and active/sterile flavor covariance: 525 exact comparisons and 42 rejected mistakes, retaining singular and zero masses without an inverse.

50. Actual pure-neutrino-Yukawa two-point Feynman-parameter UV integration: 94 positive exact controls and 12 rejected mutations, including literal phases, chiral traces, weak/Majorana factors and complex-mass parameter transport.
51. Independent common-auxiliary-mass asymptotic/radial two-point integration: 91 exact controls and 13 rejected mutations, with explicit UV/IR separation, Gamma radial residues and complete Majorana action factors.
52. Proper cubic Yukawa topology/chirality and restricted parameter-running map: 80 positive controls and 21 rejected mutations. The proper vertex UV proof is separate from the supplied two-point inputs used for the known renormalizable beta benchmark.
53. Independent proper Yukawa vertex and Majorana UV audit: 184 positive comparisons and 52 adverse controls, including literal field flow, real-scalar charge components, mass-insertion numerators and UV degree.
54. Derivative-seed external-field counterterm and canonical-epsilon RG contribution: 17 positive checks and 15 rejected mutations, using varying-scalar Fourier/Grassmann substitution and exact flavor covariance. This is not a full seed-loop integration or anomalous dimension.

55. Exhaustive one-seed/two-Yukawa proper/reducible topology, weak components and actual composite derivative placement: 960 positive comparisons and 41 adverse controls. These are labelled slot and component checks, not graph symmetry factors.
56. Actual four-lepton Feynman-parameter pole, literal Wick factors and ordered action: 70 positive checks and 11 rejected mutations, with complex-mass ordering and physical-spinor Fierz controls.
57. Independent four-lepton auxiliary-mass/Gaussian integration and action audit: 224 positive checks and 25 adverse controls, including 128 explicit Grassmann component comparisons.
58. Actual four-Higgs Feynman-parameter polynomial and local derivative/potential matching: 677 positive controls and 13 rejected mutations. Exhaustive Gram coefficients supplement generic momentum/weak checks.
59. Independent four-Higgs auxiliary-mass angular/radial integration and Wick/local-action audit: 397 positive controls and 19 mutations, including regulator cancellation, complex mass covariance and a constant-background determinant control.
60. Normalized primitive flavor-pair image, bare-mu RG weights and source-retaining scalar phase change: 71 positive checks and 11 rejected mutations. This stage uses independently calculated poles and performs no new loop integration.

61. Mixed seed/Yukawa Feynman-parameter UV residue and flavor covariance: 41 positive checks and nine rejected mutations. The action normalization has separately stated literal Wick inputs.
62. Independent mixed seed angular/auxiliary-mass integration and action audit: 31 positive checks and 14 rejected mutations, including literal Wick, chiral and weak/flavor controls.
63. Mixed source-preserving action identity and conjugate-safe field change: 17 positive checks and four rejected mutations, with independent sources, boundary and full Hermitian conjugate.

64. Correlated scalar/lepton phase action and retained sources: 16 positive checks and nine rejected mutations, including literal Higgs/lepton/Yukawa and probe variations and a conditional dimension-five insertion.
65. Independently implemented combined action audit: 33 positive checks and 16 adverse controls, retaining the Hermitian conjugate and declared interactions.
66. Rank-dependent Yukawa source obstruction and active/sterile covariance: 149 positive checks and eight adverse controls. The result concerns the selected first-order action map.

67. Selected real lepton/scalar normalization, conjugate-safe combined field changes, all declared Yukawa/probe sources, potential transport and a conditional dimension-five insertion.
68. Independently implemented real matter action audit with noncommuting flavor inputs and explicit first-jet/source comparisons.
69. Scalar field-space metric and linearized curvature before/after the radial substitution, tensor symmetries, sectional witnesses and adverse controls.

70. Common cancelling-action signs and selected joint neutral normalization, with mass/probe and scalar-background transport.
71. Independent common-action audit, including the distinction between one-loop pole transport and ordinary-field transport of the tree seed.
72. Canonical-dimension, field-content, ordered-mass, lepton-spurion and bare-mu grading for the declared source/matter sectors.

73. Subtracted four-lepton Feynman-parameter kernel at spacelike momentum, with mass and low-momentum limits.
74. Independent four-dimensional angular integration for the same off-shell triangle.
75. Four-lepton evanescent Fierz convention and its finite dimension-six contact shift.
76. Mass-resolved cancellation criterion and an explicit unequal-mass example with zero summed residue and nonzero subtracted kernel.

77. On-shell four-lepton triangle projection and two-scalar discontinuity.
78. Independent angular phase-space integration of the same cut with its spin, weak and mass factors.
79. Sterile-mass cancellation conditions for the identical weak-component cut, including reciprocal squared masses.

80. Mean forward and inverse transition-rate bound from the absorptive part in a stable gaugeless benchmark.

81. Complex dimension-five contact in the four-lepton on-shell triangle and its relative sign with the derivative interaction.
82. Joint dimension-five fit to reciprocal rates at several energies and in finite bins.
83. Dimension-five and dimension-seven contact projection with identical external legs.
84. Four-energy rate bound in one transition direction with complex local amplitudes.
85. Numerical certificate for the residual after fitting the specified amplitude coefficients.

86. Heavy Majorana tree exchange, inverse-mass moments and the low-energy expansion.
87. The two-scalar cut with both pairs of Majorana particles in their propagators.
88. Finite four-lepton box by dispersion at fixed spacelike transfer and a bound on the heavy-mass approximation.
89. Independent direct calculation of the box amplitude and its integrated rate.

90. One-loop evolution of the electron and muon mass moments in the four-singlet theory.
91. Scalar quartic contribution to the electron interaction at zero external momentum.
92. Audit of the one-loop dimension-five matching for the electron-flavor texture.
93. Dependence of the leading four-lepton rate on the electron Yukawa ratio.
94. Scalar rescattering contribution linear in the quartic coupling in the four-lepton amplitude.
95. Consistency of three reciprocal mean rates and a directional rate difference for finite changes in the electron coupling ratio.

96. Pole-normalized charged-scalar spectral density from the Yukawa interaction.
97. Three-particle discontinuity for a lepton–singlet pair and the other scalar.
98. Bound on the regular tree contributions near the first three-particle threshold.
99. Complete three-particle cut between the first two singlet thresholds, including interference among tree diagrams.
100. Explicit pure-Yukawa scale logarithm from running the parameters of the leading four-lepton amplitude.
101. Finite two-loop amplitude and interference from the two scalar propagator insertions.

102. Continuum and scale-log terms in the previous four-rate consistency relation.

103. Sterile propagator insertion on the internal Majorana line.
104. Finite on-shell lepton and scalar vertex corrections.
105. External scalar and lepton residues and the renormalization-scale dependence.
106. Independent calculation of the finite vertex for production of two scalars.
107. Combined angular-averaged absorptive contributions in the declared coupling sector.
108. First two nonanalytic terms below the scalar-pair threshold in the real angular-averaged amplitude.
109. One-loop conversion of the lightest sterile running mass to a pole and the scalar decay threshold.

110. Independent calibration of the closed-sphere fermion modes.
111. Neutral fermion propagation on the archived closed-wall background.
112. Extended shell sums at the bounce, the expanding slice and turnaround, with numerical controls.
113. Upper bounds on contributions from the uncomputed fermion modes.
114. Conditional charged-matter yield in the specified singlet conversion model.
115. Geometric and matter-budget checks relating the two benchmark calculations.

For checks 86–115 the runner writes a fresh JSON file and compares its full content with the corresponding published record.

116. Reciprocal wave ports, two wall modes, time reversal and the dual stress tensor.
117. Variation of the internal reservoir interaction, power balance and estimates for late expansion.

118. Local return fluxes, scaled timing response, pressure and selected analytic bounds.

119. Conservative heat coupling, material inertia, limiting quartic and radial power.
120. Density-slope bounds with the earlier heat prescription.

121. Pressure, compression, the heat kernel and finite harmonic correction.
122. Three-variable rate law, energy, symmetric principal block and speed bounds.

123. Vacuum comparison identity and first-light coefficients.
124. Rational launch enclosure for every donor angle.
125. Driven pressure, force, energy, contraction and barrier bounds.
126. Necessary bath depletion and release rate under the comparison inequality.

127. Optimal passive capture and full-circle coupling bounds.
128. Radiation launch bounds for every donor angle.
129. Turn threshold, work budget and deadline.
130. Uniform ordinary and barrier thresholds.
131. Earlier bath depletion with radiation losses.
132. Sign reversal and projection tests.
133. Finite-time reachability and write cost.
134. Two-coordinate capture with clock access.
135. Finite rotation, barrier crossing and first turn.
136. Accelerated expansion for 18000 model time units.
137. Finite maximum and renewed contraction.
138. Growth before and at maximum radius.

139. Smooth capture bounds for local input power.
140. Density trigger and scalar climb with bath exchange.
141. Autonomous first turn and recollapse estimates.
142. Pressure and entropy of the scaled and unscaled responses.
143. Positive density propagation and first light constraints.
144. Gauge triplet on a round three-sphere.

145. Force budget on the published HDblast turning histories.
146. Pressure integral and waiting limits.
147. Measurement lag and delayed climb bounds.
148. Finite response energy and sound speed.
149. Normalized relaxation through the first turn.
150. Thermal work and rotation variance.

151. Current action, pressure and work.
152. Finite spectrum and uniform first minimum.
153. Quantum work moments for prescribed motion.
154. HDblast impulse and two-pulse discrimination.
155. Common events in two reservoir grids.
156. Conformal field and material speed test.

157. Continued expansion through the first oscillator echo.
158. Positive gross return of comoving work.
159. Tensor Einstein equation and junction conditions.
160. Moving boundary energy and rapidity.
161. Two-shell transmission and trace inequalities.
162. Narrow-packet transmission and amplification.
163. Three-site quadrupole reconstruction.
164. Mixtures of shifted oscillator spectra and independent frequency errors.
165. Net comoving work from a backward momentum estimate.

166. Scalar material perturbations and hidden oscillator response.
167. Scalar junction conditions in two gauges.
168. Intrinsic curvature, Weyl constraints and material expansion.
169. Analytic shell extension and volume comparison.
170. Angular threshold for local reversal.
171. Five-dimensional scalar vacuum reconstruction.
172. Master wave boundary and density constraint propagation.
173. Compensated impulse and intrinsic curvature benchmark.

174. Spherical source, null energy and material flow.
175. Activation time and hidden marker perturbation.
176. Angular minimizer and compensated profiles.
177. Constraints on pulse histories from quiet oscillator data.
178. Sensitivity to errors in oscillator records.
179. History derivatives and spatial forcing.
180. Finite mismatch estimate for smooth drives.
181. Causal domain for two moving shells.
182. Trip count and stretching of the radial return map.
183. Deformed scalar bulk energy and endpoint flux.
184. Two-sided pressureless junction and dust conservation.
185. First two scalar and tensor reflection coefficients.
186. Local reconstruction of the donor and its conditioning.
187. Comoving dust front and density.
188. Wall return, density equation and front coefficients.
189. Scalar-only inference from five degrees and conditioning.
190. Numerical dust step and exact interior test wave.

191. Variation of the local clock and the memory integral.
192. Omitted harmonics and fixed history estimates.
193. Integrated correction and jumps at the shoulder.
194. Joint limit of time and bandwidth at activation.
195. Equal stresses with opposite local volume changes.
196. Quiet history restriction on isolated phase rotations.
197. Two prescribed pulses with equal energy in every mode.
198. Moment cancellation for a change of composition.
199. Delayed return after equal energy and zero force.
200. Causal convolution against individual rotations.
201. Paired sensitivities and resolution of the dust signal.

202. Intrinsic matter dynamics and vacuum junction identities.
203. Signed geometry and the rest-frame pressure condition.
204. Corrected radiation label and prescribed pole rates.
205. Restrictions on residual stores from the original loading.
206. Field displacement from finite oscillator records.
207. Joint energy requirement for displacement and force.
208. Compensated initial moments at scalar release.
209. First angular coefficients for uniform stress data.
210. Material clocks and ordering of the volume extrema.
211. Effect of tidal data on the cubic coefficient.
212. Minimum mean change under tidal cancellation.
213. Unforced scalar variation with fixed total energy density.
214. Coalescence of local turns near homogeneous data.

215. Equal-clock wave reconstruction and characteristic identities.
216. Causal orders for vacuum scattering and the dust return.
217. Trigger saturation and the sign of the rate after saturation.
218. Incident regularity and approximation bounds.
219. Mass matching and the homogeneous work bound.
220. Energy adjustment preserving three oscillator moments.
221. Waiting interval for matching the original cutoff stores.
222. Sufficient conditions for a turn along a material trajectory.
223. Force and density restrictions at a local turn.
224. Angular averages, a frequency cutoff and pointwise signs.
225. Tidal gradients and equal algebraic curvature data.

226. Causal emission times and radial support.
227. Inverse transmission through moving dust.
228. Least initial wave energy and the null endpoint.
229. Rational bounds for the regular interior solution.
230. Tidal steps and derivative bounds at the receiver.
231. Finite bandwidth in the receiver clock.
232. Compact stress, supporting density and dust mass.
233. Orbit support and twenty particle moments.

234. Free particle stresses and sharp snapshot counts.
235. Clock action, stress variation and signs.
236. Proper time energy, clamped gap and sharp switch cost.
237. Complete stress of a switched scalar perturbation.
238. Kinetic Hessian and characteristic speeds.
239. Weighted edge energy and growing tests.
240. Synchronization probability and preparation information.

241. Six launch derivatives, sharp switch and ellipse gain.
242. Radial stress, containment and stationary support.
243. Preparation records and project inventory.
244. Tail gradient tradeoff and finite gain.
245. Vacuum potential and literature records.
246. Static emitter layers and project inventory.
247. Enclosed mass from optical data and a partial band ambiguity.
248. Elastic shear action and scalar edge obstruction.
249. Tensor normalization and collisionless response.
250. Thin shell potential and scattering phase.
251. Tensor spectrum of the static emitter and project inventory.
252. Optimal reading times and bounded error for three populations.
253. Scalar master references and literature inventory.
254. Conserved silent sources and reciprocity.
255. Static shell ripple asymptotics and project inventory.
256. Exact forward ambiguity and return sampling certificate.
257. Quiet launch flux bounds and project inventory.
258. Transmission against three analytic moments.
259. Exact error thresholds for two material laws.
260. Rate variance and the isotropic comparison.
261. Radial tide and independent vacuum transfer.
262. Layer trajectories with a relaxing pressure.
263. Circular orbit propagator and angular kernel.
264. Stationary directions and five shear responses.
265. Coupled tensor energy and mass signs.
266. Two shear probes and the fourth moment.
267. Circular streams on the two-sphere.
268. Local tidal readout and constraint calibration.
269. Rational positivity bound for the compact sphere.
270. Cell averages and noise in the fourth moments.
271. Initial stress and the causal tidal integral.
272. Geometric preparation and propagation cancellation.
273. Weighted constraints on the exterior response.
274. Characteristic propagation to null infinity.
275. Fixed-order gravitational feedback recurrence.
276. Pressure weight and feedback extrema.
277. Coupled arrival and discretization controls.
278. Six passages through the particle response.

The full mode also includes the following numerical comparisons.

279. Great circle transport for axial harmonics.
280. Optical sphere and two vacuum stations.
281. Characteristic integrals on nonuniform grids.
282. Particle trajectories and the integrated kernels.
283. Selected coupled evolutions from source.
284. Joint refinement at four delays.
285. Vacuum transfer between two finite stations.
286. Velocity sampling and coupled response literature.
287. Axial metric and kinetic reduction.
288. Triangular kernels for the exterior scan.
289. Local elimination for mixed exterior profiles.
290. Velocity rings and four calibrated probes.
291. First tidal coefficients and gain errors.
292. Interval bounds on the three launch radii.
293. Independent particle integration for the exterior tests.
294. Frozen response and recovery from a velocity measure.
295. Null projection and exterior signal literature.
296. Finite delay transport of a prescribed axial pulse.
297. Einstein identities and pressure inversion.
298. Positive distributions on the Buchdahl metric.
299. Isotropic pressure and literature review.
300. Independent integration in areal radius.
301. Direct phase space and radial transport comparison.
302. Sharp angular degree threshold.
303. Minimal sign changes by Jacobi profiles.
304. Tidal derivatives and the velocity hierarchy.
305. Attainable tangential profiles and weighted norm.
306. Three stations and affine calibration drift.
307. Radial frequency shifts and round trip times.
308. Scalar reflection and transmission fronts.
309. Scalar stress and independent particle fluxes.
310. Finite mass shear and scalar limits.
311. Orbit sums and residue ranks.
312. Independent exponential grid for the shear data.
313. Interval signs and finite transmission crossing.
314. Stationary tides on two numerical grids.
315. Transmission with unknown relaxation parameters.
316. Independent elimination from the two transmitted histories.
317. Return laws and the triangular integral equation.
318. Second calculation of the three angular coefficients.
319. Exceptional rate pair by triangular matrices.
320. Quiet cloud and moving receiver at three degrees.
321. Receiver refinement and failed recovery across grids.
322. Early reflection and two quadrature orders.
323. Two angular degrees and the full moment recurrence.
324. Degree twenty receiver contrast for six initial clouds.
325. Recovery from a separately evolved mixture.
326. Spatial and time refinement of the receiver contrast.
327. Dust transmission and expansion moments for stress differences.
328. Material boundary estimates and constrained variations.
329. Sourced scalar master equation from Einstein components.
330. Independent characteristic integration of the matter source.
331. Scalar compression ambiguity and local evolution.
332. Short pulses at the arrival diagonal.
333. Two angular modes and optical consistency bounds.
334. Characteristic cells and direct shear differences.
335. Finite mass wave transmission and signed traces.
336. Wave grid and source refinement.
337. Radial dynamics and static optical delay.
338. Matched spherical clocks and donor retuning.
339. Full source evolution against a shrinking domain.
340. Dominant energy condition across all angles.
341. Seventeen tail lengths at fixed duration.
342. Thin tail rates and mass coefficients.
343. Finite source budgets and timing distortions.
344. Phase locking with bounded sensitivity.
345. Material response at two activation scalings.
346. Angular synthesis, endpoint cancellation and interpolation.
347. Phase reference, waveform loss and switch tradeoff.
348. Narrow band shear and radial transformations.
349. Shared gate and first correction through both boundaries.
350. Local material prediction, convergence and radial offsets.
351. Spatial changes and band cost.
352. Finite duration stress rates in three launch designs.
353. Finite source mass from two angles and stress rates.
354. Spatial energy and conserved pressure at two edges.
355. Local oscillator spectrum and time evolution.
356. Translation through the dust and amplitude optimization.
357. Preparation and free replay from two choices of initial data.
358. Interior replay at degrees two and forty-eight.
359. Reconstruction and forward tests with 16,384 oscillators.
360. One-sided derivatives of the inverse wave at saturation.
361. Cubic return of the rate at three angular degrees.
362. Smooth trigger and the limiting third derivative of the profile.
363. Nonlinear angular Taylor evolution and scale of the interval.
364. Independent direct oscillator and conserved momentum evolution.
365. Evolution after a prescribed preparation with nonzero energy.
366. Uniform marker change by independent rotating coordinates.
367. Finite memory and exponential controls at degree 2.
368. Finite memory and exponential controls at degree 12.
369. Finite memory and exponential controls at degree 20.
370. Finite memory and exponential controls at degree 48.
371. Paired uniform perturbations and causal timing.
372. Vacuum continuation of the marker perturbation.
373. Moving donor and material response through the first turn.
374. Coupled scalar gravity and material evolution on a null triangle.
375. Moving shell clocks and causal paths.
376. Ray compression and packet energy transfer.
377. Exponential reservoir at two resolutions.
378. Independent conformal time reservoir evolution.
379. One oscillator and later extrema.
380. Canonical pair and independent energy return.
381. Spectral mean and vacuum variance.
382. Delayed exchange and retuning with LSODA.
383. Physical response without assigned tracker energy.
384. Radau with positive mismatch energy.
385. Matched first events and turn times.
386. Sensor lag from first light.
387. Comoving replay of the sensor split.
388. Local release at two resolutions and delayed controls.
389. Independent comoving Radau trajectories and long expansion.
390. Static barriers and matched displacement tests.
391. Curvature and magnetic amplitude at cutoff.
392. Capped receiver and finite release at two resolutions.
393. Independent Radau comparison and thermal swaps.
394. Local thermal contact and duration scaling.
395. Thermal transitions in the coupling cap.
396. Two shared templates and shifted pulses on the wall clock.
397. One or both amplitudes released on a fixed schedule.
398. Donor-clock capture and staged release.
399. Long expansion in logarithmic radius and constraint comparison.
400. Driven physical-energy calculation at two resolutions.
401. Separate comoving Radau comparison and first-light scaling.
402. Incoming amplitude sign on the launch interval and pulse overlap.
403. Forty-eight time-dependent compression tests.
404. Complex-step derivatives and the first correction to attenuation.
405. Seventeen immediate transfers and 84 later preparations.
406. Independent energy and sound-speed checks on the finite-response backgrounds.
407. Seventeen heat-carrier trajectories and the sign of the transverse coefficient.
408. Independent integration of the two reference pulses with two heat laws.
409. Twelve matched intervals through the first reflected launch pulse.
410. Separate donor-time calculation of the same twelve intervals.
411. First echo and fourteen signed input histories.
412. Independent reservoir energy and displacement calculation.
413. Seventeen source mixtures, two archived controls and four late states with a conformal echo test.

414. Six pulse cases with midpoint refinement and DOP853 comparison.
415. A separate Hadamard-rotated Radau review, sign and zero-momentum controls, and weak-pulse comparison.
416. [GitHub supplement](../checkpoint_2026_12_12/compression/TRANSFER.md) on matching pressure and scalar force across 23 transfer states. The two background solvers use separate coordinates.
417. [Mixed preparations and a failed inverse across grids](../checkpoint_2026_12_19/compression/PREPARATION.md).

The baseline input-manifest check is an additional stage. The wrapper reports each stage and exits nonzero on any failure. Temporary outputs are not written over shipped receipts.

Counting the root payload check gives 280 quick stages and 419 full stages. The exterior signal edition had 407 full stages. The hidden velocities edition had 393 full stages. The hidden orbits edition had 378 full stages. The tidal return edition had 368 full stages. The quiet cloud edition had 358 full stages. The earlier preparation supplement brought the total to 351. The scalar response archive had 350 full stages. The preceding tensor wave edition had 339 full stages. The pulse budget edition had 329 full stages. The shared trigger edition had 318 full stages. The internal clocks edition had 305 full stages. The wave source edition had 295 full stages. The incoming wave edition had 285 full stages. The local contraction edition had 270 full stages. The finite memory edition had 254 full stages. The pulse and echo edition had 238 full stages. The local bounce edition had 218 full stages. The net return edition had 209 full stages. The tensor wave edition had 207 full stages. The oscillator edition had 198 full stages. The finite response edition had 187 full stages. The autonomous transfer edition had 175 full stages. The coherent capture edition had 165 full stages. The previous driven shell edition had 145 full stages. The previous GitHub transfer supplement had 138 full stages. The archived compression edition has 137 full stages. `verification/PUBLICATION_REPLAY.json` preserves the earlier September replay; `verification/OPERATOR_REPLAY_LINUX.json` records the October 1 edition. The root and numerical checkpoint commands must run without `-O`. The scientific derivations and limits are documented in `checkpoint_2026_10_01/`, `checkpoint_2026_10_15/` and `checkpoint_2026_10_16/`; case counts are implementation controls, not proof by sampling or proof of a complete operator basis. The two-B implementations also exhaust the 256 coefficients of their declared degree-one local momentum polynomial, bilinear in polarizations; this completeness statement relies on the proved UV degree bound.

An additional independent symbolic review is reproducible in the root pinned environment with `python -B checkpoint_2026_10_01/independent_clifford_checks.py`. Its four exact control groups include a noncommuting gauge connection and a physical-polarization trace. This optional review uses pinned SymPy/mpmath and is separate from the default replay. The same SymPy/mpmath pins are now root requirements because the selected source-packet stage requires them; the historical review requirements file remains unchanged.

The same pinned symbolic environment supports the optional general tensor-residue audit: `python -B checkpoint_2026_10_15/tensor_engine.py --self-test` (73 exact checks, including 18 independent angular-expansion comparisons and three wrong-formula controls). This reusable UV-pole helper does not calculate finite threshold terms or distinguish the full integral's infrared poles. It is separate from the default replay.

## Publication correction to replay behavior

The original checkpoint wrapper invoked every script with `-O`. In `fermion_portal/independent_review.py`, that would remove its scientific assertions. The publication wrapper runs the checkpoint scripts normally, and both it and the independent review reject optimized execution. Formula code, test values and tolerances are otherwise unchanged.

This is an implementation correction to the checking path, not a new physical result. The unchanged baseline's optimized comparison remains valid because that baseline uses explicit guards.

## What passing means

A passing check supports the named algebra, numerical tolerances and toy dynamics under their declared premises. Floating-point agreement is not a certified enclosure of every error. The scalar parent theorem, full loop matching, source energy budget, unseen experimental data and complete unification are not verified by these scripts.

The time-tail bound, numerical refinement and finite momentum interval address different omissions. They must not be merged into one universal accuracy certificate. Results can vary slightly across compatible platforms; explicit scientific tolerances control acceptance.

For a third derivation of the one-B pole, run `python -B checkpoint_2026_10_15/gauge_critic.py` in the pinned symbolic environment. It compares full shifted-numerator simplex integrals to the reduced residues, then checks source anchors, transverse terms, on-shell rows and deliberate omissions. Run without `-O`; the script rejects optimization because its scientific assertions must remain enabled. This symbolic check is optional and separate from the 93-stage full root replay.

The action/source continuation adds an optional independent audit using the same pinned SymPy environment: `python -B checkpoint_2026_10_15/operator_map/verify_operator_critic.py`. Its 45 exact controls independently check the action charges, Fourier lift, dual sign, 19-column independence and Ward rank, total currents, and flavor spectral/null-block statements. The original hypercharge receipt remains unchanged; `verification/OPERATOR_MAP_REPLAY_LINUX.json` records the extended seventeen-stage replay.

The two-B continuation is documented in `checkpoint_2026_10_15/two_gauge_leg/`. Its three standard-library scripts are included in both root modes and also run under `python3 -I -S -B -O`; they use explicit failures. The seven-diagram integration checks a previously predicted counterterm contact. The vertex audit instead checks the unintegrated Ward hierarchy including a loop-momentum shift; it is not a third integration. The new `verification/TWO_GAUGE_REPLAY_LINUX.json` records the twenty-stage replay. Earlier receipts retain their historical stage counts. The conditional three-B Ward consequence is not an integrated three-B result.

The electroweak/source packet in `checkpoint_2026_10_15/electroweak_source/` adds two standard-library stages and one SymPy stage to both root modes. Its weak scripts also run with `python3 -I -S -B -O`; its source checker uses `python3 -I -B -O` in the pinned environment. The latter has explicit failures, not removable assertions. `verification/ELECTROWEAK_SOURCE_REPLAY_LINUX.json` records the extended full replay. The one-W pole is independently integrated; the combined source reduction instead certifies an EOM equivalence of previously matched operators. Neutral-photon cancellation concerns the selected simple pole after the constant neutral-Higgs projection, not a finite amplitude or a physical dipole beta function.

The field-change continuation in `checkpoint_2026_10_15/field_redefinition/` adds five SymPy stages. Their explicit failures remain active under `python -I -B -O`; use that isolated command only for these standalone symbolic checkers, while retaining normal execution for the root runner and numerical historical checks. `verification/FIELD_REDEFINITION_REPLAY_LINUX.json` records the extended twenty-eight-stage full replay. The new calculations implement a selected first-order action change and its neutral quadratic normalization, plus a concrete optional lower-order insertion witness. They do not establish a complete physical coefficient vector, new loop diagrams, finite matching, a quantum Jacobian prescription or an observable. The scalar-tadpole background condition and Schur invertibility domains are part of the derivations.

The non-Abelian continuation in `checkpoint_2026_10_15/nonabelian_gauge/` adds six standard-library stages. All also run with `python3 -I -S -B -O`; the comparison harness imports only its two adjacent independently written core scripts. `verification/NONABELIAN_GAUGE_REPLAY_LINUX.json` records the thirty-four-stage full replay. These stages compare actual two-/three-gauge integrations with a separate Fourier action and Ward hierarchy. The degree bound closes external gauge multiplicity only for the declared single-seed/source primitive family at lowest gauge order. A nonzero neutral mixed photon–charged-weak local pole is not a finite amplitude or an observable prediction. No complete external-matter operator basis, physical RGE or evanescent/finite matching prescription is certified.

The interacting reduction in `checkpoint_2026_10_15/interacting_reduction/` adds four stages. The electroweak and differential-normalization scripts use the standard library and support `python3 -I -S -B -O`; the independent audit and current projection require pinned SymPy and support `python3 -I -B -O`. They implement the sourced matrix field changes, combined weak/flavor exchange, weak-current contractions and a specified local normalization of the actual packet, not new loop integrals. `verification/INTERACTING_REDUCTION_REPLAY_LINUX.json` records the thirty-eight-stage full replay. The scalar-derivative interaction remainder, composite-source derivatives, differential Majorana transpose and higher-gauge contacts are retained. Full basis closure, other external-matter diagrams and coupling sectors, mixed-order insertions, quantum/subtraction prescriptions, physical running and finite observables are outside these checks.

The operator-sector continuation in `checkpoint_2026_10_15/operator_basis/` adds five standalone stages. Three use the standard library with `python -I -S -B -O`; the separate tensor audit and seed-image checker require pinned SymPy with `python -I -B -O`. All use explicit failures and no project imports. `verification/OPERATOR_BASIS_REPLAY_LINUX.json` records the forty-three-stage full replay. Invariant nullspaces, full exterior expansions and constructive minors establish algebraic independence only for the stated nonderivative chiral field sectors. The coefficient tables transport explicit representative contributions, not totals after all derivative/source reductions. The flavor-image bound concerns raw selected projections, not physical moments or complete coefficient vectors. Full EFT EOM/subtraction closure, other loop sectors and physical running remain open.


The action completion in `checkpoint_2026_10_16/action_completion/` adds five stages. All support isolated optimized execution with explicit failures; the scalar-current and composition producer scripts and independent scalar audit use only the standard library; the independent composition and spectator-Yukawa scripts use pinned SymPy. The direct new coefficient calculations cover the specified scalar-current/spectator sectors and neutral quadratic action. The full first-order bridge is proved using the sourced action residual; every interacting vertex is not separately recomputed. `verification/ACTION_COMPLETION_REPLAY_LINUX.json` records the extended forty-eight-stage full replay. Earlier science and receipts retain their original dates and stage counts. The off-shell scalar-tadpole contribution is essential, and no stationary background is silently imposed. These classical action checks do not compute the transformed quantum 1PI effective action, a finite amplitude, total physical Wilson coefficients or running.


The derivative/source continuation in `checkpoint_2026_10_16/derivative_projection/` adds five stages. The curvature producer/audit and active producer use only the standard library; the independent active audit and complex-mass checker use pinned SymPy. All five support isolated optimized execution with explicit failures and no project imports. `verification/DERIVATIVE_PROJECTION_REPLAY_LINUX.json` records the extended fifty-three-stage full replay. The invariant ranks prove only the declared derivative placement; row transport retains exact boundaries and interaction residuals. The main active projection is complete for the declared neutrino-Yukawa/quartic reference; its spectator remainder is separately checked. The independent active route checks the neutrino-reference projection and distinguishes its scope from the producer's additional spectator calculation. A field-content slice is not threshold matching or a physical beta function. Earlier science and receipts remain unchanged.

The Yukawa-counterterm continuation in `checkpoint_2026_10_16/yukawa_counterterms/` adds five stages. The two-point/vertex producers and independent vertex audit use only the standard library; the independent two-point audit and seed-field checker use pinned SymPy. All five import no repository modules, use explicit failure guards, and support isolated optimized execution. `verification/YUKAWA_COUNTERTERM_REPLAY_LINUX.json` records the extended fifty-eight-stage replay. The two-point UV poles are actually integrated by two distinct routes; the proper cubic vertex is excluded or shown UV finite by its field flow and mass-dependent degree. The renormalizable parameter beta functions are a known restricted pure-Yukawa benchmark. The seed result is only its external-field contribution, with the bare-mu exponents differentiated explicitly; proper seed vertex and mixing poles remain uncomputed here. Earlier scientific files and receipts remain unchanged.

The October 23 seed/Yukawa continuation in `checkpoint_2026_10_23/seed_yukawa/` adds six stages. The topology checker uses only the standard library; the other five use pinned SymPy. All support isolated optimized execution with explicit guards and no repository imports. `verification/SEED_YUKAWA_REPLAY_LINUX.json` records the sixty-four-stage full replay. Two independently authored integration routes agree for each new four-lepton and four-Higgs pole. Their dimensional-descending mass dependence is a retained-field UV effect, not threshold matching. The normalized flavor image and projected scale inputs remain primitive Green-coordinate statements. The mixed matter pole was still open at that checkpoint and is addressed below. Original source transport, complete physical/evanescent reduction and finite observables remain open. Earlier scientific files and receipts are unchanged.

The October 26 mixed-Yukawa continuation in `checkpoint_2026_10_26/mixed_yukawa/` adds three stages. They use explicit failures and no repository imports. `verification/MIXED_YUKAWA_REPLAY_LINUX.json` records the extended sixty-seven-stage full replay. The two integration routes independently extract the mixed UV residue; the source-identity checker is an algebraic action-coordinate calculation and does not add another loop integration. The Hermitian-conjugate packet and interaction sources are retained. These are restricted primitive matter-sector results, not a complete physical or evanescent operator basis, finite matching or observable prediction. Earlier scientific files and receipts remain unchanged.

The combined matter continuation in `checkpoint_2026_10_26/combined_matter/` adds three standalone stages. `verification/COMBINED_MATTER_REPLAY_LINUX.json` records the extended seventy-stage full replay. These checks transport earlier loop inputs through a specified first-order action-coordinate map; they do not perform another loop integration or establish complete physical running, an observable or independent human peer review. Interaction and probe sources are retained, and earlier scientific files and receipts remain unchanged.

The October 30 real matter continuation in `checkpoint_2026_10_30/real_matter/` adds three standalone symbolic stages. `verification/REAL_MATTER_REPLAY_LINUX.json` records the extended seventy-three-stage full replay. The producer and independent audit transport previously integrated matter poles through a specified conjugate-safe first-order normalization while retaining interactions and lower-order sources. The separate geometry program checks the actual scalar metrics and linearized curvature before and after the radial map. Its nonflattening conclusion applies to derivative-free scalar coordinate changes in that selected truncated sector; it does not complete a derivative-dependent EOM reduction or establish spacetime geometry. No new loop, physical running, finite observable, external novelty or independent human peer review is certified. Earlier scientific files and receipts remain unchanged.

The November 4 common action continuation in `checkpoint_2026_11_04/common_action/` adds three standalone symbolic stages. `verification/COMMON_ACTION_REPLAY_LINUX.json` records the extended seventy-six-stage full replay. These stages check a common cancelling-action convention for earlier selected counterterms and loop poles, its neutral mass/probe/source transport, ordinary-field action on the tree seed and the sector grading needed before RG projection. They use previous loop inputs and perform no new integration. They do not prove a complete physical operator basis, quantum source map, full anomalous dimension, finite matching or an observable. Earlier scientific files and receipts remain unchanged.

The [November 19 calculation](../checkpoint_2026_11_19/four_lepton/00_READ_FIRST.md) adds four stages covering the finite subtracted four-lepton graph, its local Fierz-convention dependence and a condition for cancellation at every spacelike momentum. Its [full replay receipt](../verification/FINITE_FOUR_LEPTON_REPLAY_LINUX.json) records both historical and new checks. The graph is evaluated on a declared Euclidean momentum slice. Interpreting a physical process requires a complete amplitude.

The [on-shell four-lepton calculation](../checkpoint_2026_11_19/on_shell/00_READ_FIRST.md) adds the triangle calculation, an independent two-scalar phase-space integral, a test of sterile-mass identifiability and a lower bound on the mean rate in a stable gaugeless flavor-transition benchmark. The [84-stage full replay](../verification/ON_SHELL_CUT_REPLAY_LINUX.json) includes these four checks. The amplitude is evaluated at one derivative seed and two neutrino Yukawa vertices with massless external leptons. Squaring its absorptive part enters the leading rate bound under the specified benchmark assumptions.

The [energy-scan calculation](../checkpoint_2026_11_19/energy_scan/00_READ_FIRST.md) adds five checks of the on-shell amplitude and rates with an independent dimension-five interaction. The [89-stage full replay](../verification/ENERGY_SCAN_REPLAY_LINUX.json) includes the complex triangle, reciprocal point and bin scans, contact projection and single-direction tests.

The [two-pair Majorana calculation](../checkpoint_2026_11_19/uv_completion/00_READ_FIRST.md) adds four checks for a specified renormalizable flavor model. Its [93-stage full replay](../verification/UV_COMPLETION_REPLAY_LINUX.json) identifies each matched receipt.

The [QCDLoop reference](../checkpoint_2026_11_19/uv_completion/QCDLOOP.md) supplies a pinned external scalar-integral library, a C++ driver and its numeric output. The offline replay compares the dispersion calculation with the stored external values. The separate commands in the reference regenerate them with QCDLoop.

The [radiative stability calculation](../checkpoint_2026_11_19/radiative_stability/00_READ_FIRST.md) follows the tree-level electron cancellation in the four-singlet model. The [99-stage replay](../verification/RADIATIVE_STABILITY_REPLAY_LINUX.json) identifies the programs and matched records for the running, the scalar quartic term, the dimension-five matching audit, the change in the leading rate when the input Yukawa ratio varies, the scalar rescattering term, and the finite-detuning rate consistency test.

The [Yukawa continuum calculation](../checkpoint_2026_11_19/yukawa_continuum/00_READ_FIRST.md) derives the scalar spectral density, checks its three-particle discontinuity and evaluates the propagator insertion in the four-lepton amplitude. It also determines the scale logarithm from one-loop running. The [full replay](../verification/YUKAWA_CONTINUUM_REPLAY_LINUX.json) verifies all seven records.

The [November 20 two-particle calculation](../checkpoint_2026_11_20/two_particle_cut/00_READ_FIRST.md) adds 7 stages. The calculations check the sterile propagator and external residues, the production vertex by two routes, the sum over the open intermediate states, its fixed-order threshold expansion and the effect of converting the sterile mass to its pole value. [Full replay receipt](../verification/TWO_PARTICLE_CUT_REPLAY_LINUX.json)

The [closed-wall fermion calculation](../checkpoint_2026_11_20/wall_fermions/00_READ_FIRST.md) adds 6 regenerated records. The publication replay ran in two phases. It ran the inherited stages on a fresh disposable archive of candidate.23, verified that their stage definitions, pinned environment and published computational inputs exactly match those in candidate.24, and ran the new stages on the final verified candidate.24 snapshot. The receipt records both manifests, the parent commit and which stages ran on each snapshot. The command above replays the entire candidate directly in one invocation. [Combined replay receipt](../verification/WALL_FERMION_REPLAY_LINUX.json)


The [12 December wave calculation](../checkpoint_2026_12_12/wave_capture/00_READ_FIRST.md) adds two symbolic checks and one full numerical comparison. See [the 122-stage receipt](../verification/WAVE_CAPTURE_REPLAY_LINUX.json). The inherited computation ran on a fresh archive of the preceding commit. Its inputs and commands are unchanged. Three additional checks ran on a disposable copy of this edition. The receipt identifies both phases. The late theorems require the stated assumptions. A floating-point trajectory reaching the sufficient conditions is numerical evidence.

The [first echo calculation](../checkpoint_2026_12_12/first_echo/00_READ_FIRST.md) adds three checks. The [125-stage receipt](../verification/FIRST_ECHO_REPLAY_LINUX.json) includes that edition’s manifest check, 118 inherited subprocesses from the December 12 replay of the November parent and six wave and echo stages run on that edition. Every inherited computational file, the corresponding commands and the output comparison logic were checked against the parent. Run the full mode to repeat all stages in a single invocation. The exact bounds are conditional on entry assumptions. They are not error bars on the numerical trajectories.

## Material pressure and the heat channel

The [131-stage receipt](../verification/MATERIAL_REPLAY_LINUX.json) combines the payload check, a fresh 124-subprocess replay of the December first-echo parent and six [material checks](../checkpoint_2026_12_12/material/00_READ_FIRST.md) run on the extended tree. Parent computational files were compared byte for byte and the runner was checked for the six additions and scope text. The two phases use the same environment. The full command runs all stages on a temporary copy in one invocation. Neither this record nor agreement between solvers certifies a physical model.

## Compression and finite propagation

The [137-stage receipt](../verification/COMPRESSION_REPLAY_LINUX.json) covers the payload check, a fresh 130-subprocess replay of the material pressure parent and six [compression checks](../checkpoint_2026_12_12/compression/00_READ_FIRST.md) run on the extended tree. All inherited computational inputs and scripts matched byte for byte and the runner changes were restricted to those additions and scope text. Both phases use the same environment. The full command repeats all stages in one invocation. The local propagation and energy arguments also require the inequalities and hypotheses in the notes.

## Driven material edition

The [145-stage record](../verification/DRIVE_REPLAY_LINUX.json) combines a fresh replay of all 137 earlier subprocesses at the transfer supplement revision with seven [new checks](../checkpoint_2026_12_12/drive/00_READ_FIRST.md) and the current manifest. The previous computational files match byte for byte. The validation script changes add the new path, copy step, seven tests and a scope sentence. Run the full command above for a single invocation. Numerical agreement and exact arithmetic checks support the stated model results. They do not replace review of the proofs.

## Coherent capture edition

The [165-stage record](../verification/COHERENT_REPLAY_LINUX.json) combines a fresh replay of the preceding 144 subprocesses with 20 [new checks](../checkpoint_2026_12_12/coherent/00_READ_FIRST.md) and the current manifest. The earlier computational files agree byte for byte. The runner adds the path, copy step, tests and a scope sentence. Use the full command above for a single invocation. Checkers verify identities, inequalities and numerical comparisons. The derivations still require scientific review.

## Autonomous transfer edition

The [175-stage replay](../verification/AUTONOMOUS_REPLAY_LINUX.json) combines the payload check, 164 inherited subprocesses rerun from the previous Git archive and ten [additional checks](../checkpoint_2026_12_12/autonomous/00_READ_FIRST.md). Four interleaved groups ran on separate copies. The optimized comparison needed the ordinary baseline in its group, so that group was rerun with the prerequisite and the duplicate result counted once. Inherited computational inputs agree byte for byte. The runner adds the directory and copy step, ten entries and a scope sentence. The full command above runs them together. The optional figure uses Matplotlib 3.10.8 outside the verification environment.

## Finite response edition

The [187-stage replay](../verification/RESPONSE_REPLAY_LINUX.json) includes the payload check, 174 inherited subprocesses and twelve [new checks](../checkpoint_2026_12_13/response/00_READ_FIRST.md). The release replay used separate temporary copies for groups of checks. The earlier checks ran from the previous Git archive, with the baseline and its optimized comparison together. Inherited computational inputs agree byte for byte. The runner adds the directory and copy step, twelve entries and a scope sentence. The full command runs them together. The optional figure uses Matplotlib 3.10.8.

## Oscillator reservoir edition

The [198-stage replay](../verification/BATH_REPLAY_LINUX.json) includes a payload check, 186 inherited subprocesses and eleven [new checks](../checkpoint_2026_12_13/bath/00_READ_FIRST.md). The release replay used separate temporary copies for groups of checks. Earlier checks ran from the previous Git archive, keeping the baseline and optimized comparison together. Inherited computational inputs agree byte for byte. The runner adds the directory and copy step, eleven entries and a scope sentence. The full command runs them together. The optional figure uses Matplotlib 3.10.8.

## Tensor wave edition

The [207-stage replay](../verification/TENSOR_REPLAY_LINUX.json) includes the payload check, 197 inherited subprocesses and nine [new checks](../checkpoint_2026_12_14/tensor/00_READ_FIRST.md). The earlier scripts ran from a Git archive of the preceding edition in four groups. The new scripts ran in three groups. All inherited computational files were compared byte for byte. The runner adds the directory, copy step, nine entries and a scope sentence. The full command runs them together. The optional figure uses Matplotlib 3.10.8.

## Net return edition

The [209-stage replay](../verification/NET_REPLAY_LINUX.json) includes the payload, 206 inherited scripts run afresh in four groups from a Git archive of the tensor edition, and two [new checks](../checkpoint_2026_12_14/net/00_READ_FIRST.md) on a temporary copy. The earlier scripts and study files were matched byte for byte. The helpers check scalar inequalities with rational arithmetic. The spectrum checker also samples four finite sums numerically on two Fourier grids. The analytic implications require separate mathematical review.

## Scalar perturbations and local volume

The [218-stage replay](../verification/SCALAR_REPLAY_LINUX.json) includes the payload, 208 inherited scripts run afresh in four groups from a Git archive of the net return edition, and nine [new checks](../checkpoint_2026_12_15/scalar/00_READ_FIRST.md) in three groups on temporary copies. All inherited scientific files were matched byte for byte. The characteristic solver compares three grids with the reference values and tests the trace and density constraints. Symbolic and numerical checks support the derivations. They do not independently establish the physical assumptions.

## Spherical pulse and moving pressureless donor

The [238-stage record](../verification/RETURN_REPLAY_LINUX.json) combines the current payload check, 217 inherited subprocesses run afresh on the archived pulse supplement in four groups and 20 [pulse](../checkpoint_2026_12_15/pulse/PYTHON.md) and [return](../checkpoint_2026_12_15/return_wave/00_READ_FIRST.md) checks on temporary copies in three groups. All inherited scientific files were compared byte for byte. The earlier two standalone JavaScript calculations were also run separately. No numerical enclosure, experimental confirmation or independent scientific review follows from a passing replay.

## Finite memory and local volume change

The [254-stage record](../verification/MEMORY_REPLAY_LINUX.json) combines the root manifest check, all 237 inherited subprocesses run afresh in four groups on a Git archive and 16 [finite memory checks](../checkpoint_2026_12_15/memory/00_READ_FIRST.md) run in five groups on temporary copies. The earlier computational files were compared byte for byte. For a sequential replay run `python -B verify.py --full` from the root in the pinned environment. The four angular checks recompute 48 evolutions in total. The quick checks inspect the reference values and test the history method separately. Assertions check particular identities, inequalities and numerical tolerances. They cannot certify the entire analytic argument, discretization error or empirical validity.

## Local contraction and the radiation label correction

The [270-stage record](../verification/REACH_REPLAY_LINUX.json) covers the root manifest, 253 inherited subprocesses rerun on a Git archive in four groups and 16 [new stages](../checkpoint_2026_12_15/reach/00_READ_FIRST.md) in four groups on temporary copies. All earlier baseline and checkpoint files were compared byte for byte except the corrected [preparation note](../checkpoint_2026_12_15/memory/TRANSLATION.md). No inherited computational inputs or scripts changed. The new checks include a direct reconstruction of the intended energy density. For sequential reproduction run `python -B verify.py --full` at the root with the pinned dependencies. These checks cover selected algebra, inequalities, numerical comparisons and file integrity. They do not certify every argument or demonstrate empirical validity.

## Incoming gravitational waves and benchmark provenance

The [285-stage record](../verification/CAUSAL_REPLAY_LINUX.json) covers the root payload manifest, 269 inherited subprocesses and 15 [new stages](../checkpoint_2026_12_15/causal/00_READ_FIRST.md). The publication replay groups subprocesses on temporary copies and reassembles them in runner order. The inherited inputs come from a Git archive of the previous main revision. All earlier baseline and checkpoint files were compared byte for byte to those in this edition. The new checks use temporary copies of the final payload. For sequential reproduction run `python -B verify.py --full --output /tmp/toe-replay.json` with the pinned dependencies, then `python -B verification/check_pair.py /tmp/toe-replay.json`. The second command checks the pulse benchmark and its independent Radau comparison. The release also includes checksums for the files outside the manifest, excluding the checksum list itself.

**Correction to the publication records for Editions 31 through 39.** The grouped replays ran both fermion pulse programs. The independent Radau step used the shipped benchmark on a separate copy. The embedded benchmark in those records identifies NumPy 2.5.3, while the replay environments identify NumPy 2.3.5. Those records therefore cannot document a comparison to the fresh benchmark from the same run. This concerns the archived comparison and leaves the later shell derivations unchanged. The standard sequential command already runs the two programs together.

For this record the benchmark and Radau stages share one temporary tree in that order. We checked the software versions, the SHA-256 of the regenerated benchmark against the input hash reported by Radau, and the Radau output against the embedded review. The older records are preserved. Passing tests check the stated cases, algebra and numerical convergence. They cannot certify every proof or establish empirical validity.

## Preparation of the incident wave and matter constraints

The [295-stage record](../verification/INCIDENT_REPLAY_LINUX.json) includes the root payload check, 284 inherited subprocesses run again on an archive of Edition 40 in 35 groups, and ten [new stages](../checkpoint_2026_12_15/incident/00_READ_FIRST.md) on temporary copies in four groups. All inherited baseline and checkpoint files matched byte for byte. The pulse benchmark and Radau comparison ran on the same temporary copy in dependency order. The report assembles the stages in sequential runner order. Reproduce with `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` in the pinned environment. The checks test identities, numerical convergence and controls. They cannot prove source feasibility or establish empirical validity.

## Internal clocks and gravitational waves

The [305-stage record](../verification/EMITTER_REPLAY_LINUX.json) includes the root payload check, 294 inherited subprocesses run again on an archive of Edition 41 in 35 groups, and ten [new stages](../checkpoint_2026_12_18/emitter/00_READ_FIRST.md) on temporary copies in four groups. All inherited baseline and checkpoint files matched byte for byte. The pulse benchmark and Radau comparison ran on the same temporary copy in dependency order. The report assembles the stages in sequential runner order. Reproduce with `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` in the pinned environment. Algebra checks and numerical controls do not replace review of the analytic estimates or establish physical realizability.

## Shared trigger and wave preparation

The [318-stage record](../verification/SYNC_REPLAY_LINUX.json) includes the root payload check, 304 inherited subprocesses run again on an archive of Edition 42 in 36 groups, and thirteen [new stages](../checkpoint_2026_12_18/synchronization/00_READ_FIRST.md) on temporary copies in four groups. All inherited baseline and checkpoint files matched byte for byte. The pulse benchmark and Radau comparison ran on the same temporary copy in dependency order. The report assembles the stages in sequential runner order. Reproduce with `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` in the pinned environment. Algebra checks and numerical controls do not replace review of the analytic estimates or establish physical realizability.

## Pulse budget edition

The [329-stage record](../verification/BUDGET_REPLAY_LINUX.json) combines the current payload check, all eleven [new stages](../checkpoint_2026_12_18/budget/00_READ_FIRST.md), 62 selected reruns from the previous edition and 255 carried results. The latter came from the full earlier replay after matching inherited inputs byte for byte. The selected stages included all thirteen shared trigger tests. See `replay_provenance` for parent indices, hashes, verification and group details. New tests ran on temporary copies in four groups. The record uses the sequential order. For a fresh run of everything use `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` in the pinned environment.

To regenerate just the chart values, run `python -B check_scan.py --csv` from `checkpoint_2026_12_18/budget`, redirecting stdout outside the repository. Each series plots the lower estimate divided by its own sampled minimum. Numerical comparisons are convergence controls. The analytic derivations, constitutive assumptions and interpretation still require independent scientific review.

## Tensor wave edition

The [339-stage record](../verification/MEDIUM_REPLAY_LINUX.json) combines the current payload check, all ten [new stages](../checkpoint_2026_12_18/medium/00_READ_FIRST.md), 225 selected reruns from the previous edition and 103 earlier results. The reruns included all eleven pulse budget tests. The remaining inputs and archived results were checked against the previous release and the earlier full replay. See `replay_provenance` for the indices, groups and hashes. The new stages ran on temporary copies in four groups. The record uses sequential order. For a fresh run of everything use `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` in the pinned environment.

Use `python -B experiment.py > /tmp/waves.csv` in `checkpoint_2026_12_18/medium` to reproduce the data. The two numerical wave methods share spherical trajectories. The optical bounds rely on calibrated ideal inputs. Passing the script checks the expected rejection of certain estimates and gives no guarantee of physical observability.

## Mixed preparations supplement

The [additional stage](../checkpoint_2026_12_19/compression/check_preparation.py) runs in full mode and takes no external input beyond the source tree and pinned environment. Its [separate output](../checkpoint_2026_12_19/compression/PREPARATION.txt) records a successful check of a failed grid transfer. The archived 350-stage record below predates this extra test.

## Scalar response edition

The [350-stage record](../verification/SCALAR_MATTER_REPLAY_LINUX.json) combines the current payload check, all eleven [new stages](../checkpoint_2026_12_19/compression/00_READ_FIRST.md), selected reruns including all ten preceding tensor wave stages and verified earlier results. See `replay_provenance.parent_replay` for the counts, hashes and zero-based indices before insertion of the new stages at index 252. The new stages ran on temporary copies in four groups. For a fresh run of everything use `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` in the pinned environment.

Use `python -B measure.py > /tmp/response.csv` in `checkpoint_2026_12_19/compression` to regenerate the signals. The exact error proof is for the saved decimals. Numerical convergence and the synthetic recovery test address different questions. The forward calculation is perturbative and depends on the assumed initial data.

## Quiet cloud edition

The [358-stage record](../verification/QUIET_REPLAY_LINUX.json) combines the current payload check, all seven [new stages](../checkpoint_2026_12_27/quiet/00_READ_FIRST.md), selected reruns including all twelve December 19 stages, and earlier results with verified inputs and provenance. The previous order is recorded in `replay_provenance.parent_replay`, including the counts, hashes and indices. The new stages ran in four groups on temporary copies, starting at zero-based subprocess index 256. A fresh sequential replay uses `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` in the pinned environment.

From `checkpoint_2026_12_27/quiet` run `python -B check_wall.py --export > /tmp/signals.csv` and `python -B echo.py > /tmp/echo.csv`. The rational witnesses use the stored decimals. The numerical checks include an expected failure of inference on refined signals. The analytic proof includes 128 exact finite comparisons and a separate induction on all remaining orders.

## Tidal return edition

The [368-stage record](../verification/TIDAL_REPLAY_LINUX.json) combines 72 checks performed for this release with 296 earlier results. The fresh checks are the public payload verification, all ten [new stages](../checkpoint_2026_12_28/response/00_READ_FIRST.md) and 61 reruns, including all seven quiet cloud stages and both numerical benchmarks. The earlier results were retained after checking the input hashes, script order and record lineage through the preparation supplement to the full Edition 43 replay. The selected parent groups and indices are under `replay_provenance.parent_replay`. New stages ran on temporary copies with the final verifier restricted to four disjoint groups, starting at zero-based subprocess index 259. No claim of a fresh full replay is made.

To run all stages use `python -B verify.py --full --output /tmp/toe-replay.json` and `python -B verification/check_pair.py /tmp/toe-replay.json` with the pinned dependencies. From `checkpoint_2026_12_28/response`, run `python -B tides.py > /tmp/tide.csv` to recalculate the data. The exact finite-grid proof uses the published decimals. The two-grid check tests numerical sensitivity separately.

## Hidden orbits edition

The [378-stage record](../verification/ORBIT_REPLAY_LINUX.json) combines 74 checks run for this release and 304 retained results. The fresh work covers payload verification, ten [new stages](../checkpoint_2026_12_30/solid/00_READ_FIRST.md) and 63 reruns including all ten tidal return stages and both numerical benchmarks. We checked the retained inputs, runner changes and stage records through the earlier supplement to the full Edition 43 replay. The groups and zero-based indices appear under `replay_provenance.parent_replay`. The ten new scripts ran in four disjoint groups on temporary copies, restricting the final verifier to those entries starting at zero-based subprocess index 263.

For a full rerun use `python -B verify.py --full --output /tmp/toe-replay.json` then `python -B verification/check_pair.py /tmp/toe-replay.json` with the pinned dependencies. From `checkpoint_2026_12_30/solid`, run `python -B shear.py > /tmp/shear.csv` to recalculate the table and `python -B check_zero.py` for the outward interval bounds and the separate numerical crossing.

## Hidden velocities edition

The [393-stage record](../verification/PHASE_REPLAY_LINUX.json) includes verification of the current payload and 392 subprocess stages. Every subprocess ran again or was new to this edition. We reran all 377 parent subprocesses on temporary copies of the parent archive in disjoint groups, checking their outputs against the archived records with allowance for elapsed times. Both numerical benchmarks ran together. We compared the computational inputs byte for byte and checked the runner changes. The fifteen [new checks](../checkpoint_2026_12_30/phase/00_READ_FIRST.md) ran in four disjoint groups on temporary copies with the final runner restricted to the new entries. These begin at zero-based subprocess index 267. See `replay_provenance` in the combined record. No earlier subprocess result was carried without a rerun.

For a single full replay use `python -B verify.py --full --output /tmp/toe-replay.json` then `python -B verification/check_pair.py /tmp/toe-replay.json` with the pinned dependencies. In `checkpoint_2026_12_30/phase` run `python -B sphere.py > /tmp/velocities.csv` to recalculate the table and `python -B check_replay.py` for the direct particle comparison.

## Exterior signal edition

The [407-stage record](../verification/FRONT_REPLAY_LINUX.json) combines a current root payload check and 406 subprocess stages. Of these subprocesses, 14 are new and 64 were rerun against the unchanged files of the parent. The other 328 come from the [full hidden velocities replay](../verification/PHASE_REPLAY_LINUX.json). This edition used targeted reruns. The record describes each group using zero-based indices in its own edition. All 1,285 parent files were compared with Git, and the earlier manifest, checksums, stage bindings and paired numerical results were checked. The 64 rerun outputs matched the archive. The new checks ran in four groups using temporary copies and the final runner restricted to those stages. Run `python -B verify.py --full` in the pinned environment for a fresh full replay.

These checks cover the [two internal preparations](../checkpoint_2027_01_01/front/00_READ_FIRST.md), projection identities, prescribed transport, the vacuum characteristic problem, inverse formulas, sign enclosures and data provenance. The coupled passage through the cloud is treated analytically. The programs do not solve the complete self-gravitating initial value problem.

## Coupled response edition

The [419-stage record](../verification/COUPLED_REPLAY_LINUX.json) combines the current root payload check with 418 subprocess stages. Twelve new checks ran on temporary copies using the final runner restricted to their entries, in four disjoint groups. We reran 33 parent checks including the 14 exterior signal checks. The remaining 373 results carry forward from the full hidden velocities replay through the exterior signal edition. Parent indices use parent ordering. All 1,318 parent files matched Git. Checks included 1,317 checksums, 1,263 manifest entries, 406 stage bindings and the paired numerical results. The 33 reruns matched their archived results.

Use `python -B verify.py --full` for a fresh full replay. The new full checks compile a shared library in a temporary directory on Linux using g++ or clang++ with C++17. They rerun selected cases and check the archived grids. To regenerate all 128 evolutions follow [the separate instructions](../checkpoint_2027_01_01/coupled/NUMERICS.md). These calculations test first arrival for a linear axial disturbance in a specified background. They cannot establish nonlinear stability or empirical detectability.
