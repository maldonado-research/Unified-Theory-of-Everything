# Research connections and search scope

The main model and all normalizations come from the earlier [oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md), [finite mixture conditions](../../checkpoint_2026_12_14/net/SPECTRA.md) and [scalar reconstruction and junctions](../scalar/SOURCES.md). The following comparisons informed this extension.

## Related projects

- [HDblast angular resolution](https://doi.org/10.5281/zenodo.25175926) motivates asking what changes when high angular degrees are absent. Here the restriction is on the physical log density, whereas limiting a numerical expansion can remove structure that is present. The [first wave calculation](https://github.com/maldonado-research/HDblast/blob/728699213cc01a9225382d3c7bdcfa48123fc189/research/HDBLAST_HIGH_ORDER_FIRST_WAVE_20261112/SYMMETRY.md) also motivates distinguishing the angular degree of a source from the response it can generate.
- [HDblast fluctuations](https://doi.org/10.5281/zenodo.25215372) adds fluctuations to a later four-dimensional calculation. As [discussed previously](../scalar/RELATED.md), its flat-gauge formulas divide by the expansion rate and cannot be continued to zero that way. The [charged thermal study](https://doi.org/10.5281/zenodo.25216780) and its [oscillator comparison](https://github.com/maldonado-research/HDblast/blob/728699213cc01a9225382d3c7bdcfa48123fc189/research/HDBLAST_THERMAL_BATH_20261215/oscillator.md) address whether the same physical process can maintain drag through large expansion. They do not supply an angular fluctuation at first light.
- The [earlier project comparison](../scalar/RELATED.json) includes black-hole propagation and other public projects. Their equations supply no substitute for the missing scalar junction conditions at a moving donor. No new coupling or numerical constant is imported from those studies.

On 15 December 2026 UTC the [exact creator-name search](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&allversions=true&size=25) returned 180 public version records across nine concepts. 170 matched ORCID 0009-0009-3937-6527. Name alone does not identify the author of the remaining ten. The review compared metadata and selected texts with the [previous search](../scalar/INVENTORY.json). These are version counts, not independent publications.

## Radiation, clocks and gravitational perturbations

[Podolský and Ortaggio](https://arxiv.org/pdf/gr-qc/0605136v1), Eqs. (23)–(30), (34)–(39), restrict higher-dimensional expanding shear-free pure radiation in the stated ansatz. [Podolský](https://arxiv.org/pdf/1006.1583v2), Eqs. (44)–(51), describes the positive-curvature photon rocket cuts and angular flux. The [moving receiver calculation](SYMMETRY.md) imposes additional restrictions through the wall stress and the loading law.

[Cai and Cao](https://arxiv.org/pdf/1306.4927v1), Eq. (3.18), retain the mixed source in the scalar Einstein equations. Its presence matters for extending through emission. In our conventions a perturbation of the outgoing metric by $\delta g_{UU}=m(U)Y/r^2$ gives $\delta T_{Ui}=m D_iY/(12r^3)$. The mixed divergence includes $\partial_r(-m/r)=m/r^2$, agreeing with $12r$ times the mixed stress coefficient. Source-free master equations cannot be used there unchanged. In the [numerical example](TRANSFER.md) the field stays dormant throughout illumination and angular metric perturbations start after cutoff.

## Moment inversion

[Karnik, Romberg and Davenport](https://arxiv.org/pdf/2006.00427v2), Eq. (1), give the prolate matrix. For unshifted signed frequencies on a history of length $D<T$, remove the diagonal phase associated with centering. The Gram matrix normalized by $1/T$ equals their matrix of size $2N$ with $W=D/(2T)$. The half-integer shifts cancel from differences. [Adcock, Huybrechs and Martín-Vaquero](https://arxiv.org/pdf/1206.4111v3), Theorem 3.1, bound an exponentially small eigenvalue for the related odd-size Fourier extension problem. The [exact history test](REACH.md) constructs a direct bound with the even-size set and frequency shifts.

[Vellucci and Samad](https://arxiv.org/pdf/2610.31956v2), Proposition A.1, discuss perturbations of exponential systems. An additive synthesis error bound on a full period can exceed the smallest singular value on a shorter interval. This motivated using a backward integral with the same data at the end of the integration interval to replace frequencies one at a time. The [alternative test](ROBUST.md) also controls changes in coefficient norm.

The literature review used 23 focused paper searches. It screened 276 ranked results with 261 distinct primary identifiers, including preprints, related versions and irrelevant matches. Six searches used a date range starting in 2025. Selected passages from a set of 32 versioned PDFs were examined. The links above are the sources used here. This was a targeted review and cannot establish priority.
