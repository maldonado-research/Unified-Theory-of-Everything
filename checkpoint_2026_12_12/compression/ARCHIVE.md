# Tensor waves and compression test different material responses

The [TOE material study](https://doi.org/10.5281/zenodo.25114856) found a positive transverse kinetic coefficient at the positive-time samples for the chosen two reservoirs. It left the response to local compression open.

[HDblast’s tensor study](https://doi.org/10.5281/zenodo.25114652) prescribes a directional response on the **donor**. The [material action](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_TENSOR_ECHO_20261212/source.md) separates a change of volume from a change of shape. The linear transverse, trace-free perturbation leaves volume unchanged. For a pure volume change the directional term vanishes, while the channel length factor obeys $\delta\log A=(p/3)\delta\log V$. Thus the clock of a stretching channel responds to compression at first order. The tensor test alone cannot determine a longitudinal wave speed or stability on the receiving shell.

Two checks clarify what can be inferred from the signal.

- At angular order 1024, replaying the fixed-end stress on the free-end background reduced the reported peak separation by about 99% for both channel laws. This [control](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_TENSOR_ECHO_20261212/README.md) shows how a change in forcing can dominate a change in propagation.
- The [follow-up](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_TENSOR_BAND_20261212/README.md) reports extrema for 49 angular orders from 1000 to 1048 on both grids. Rechecking the tables confirmed that for both channel laws the tensor amplitude decreased with a fixed end and increased with a free end over the tested ±1% timing window. The imposed spatial pattern still requires a [preparation mechanism](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/research/HDBLAST_TENSOR_BAND_20261212/causality.md).

## Public inventory on 12 December 2026

At 07:12 UTC the [Zenodo query](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&allversions=true&size=25&sort=mostrecent) returned 144 versions across nine concepts. All [141 earlier IDs](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/7c0f4d5d6451aca59a756000458af883cb35e454/checkpoint_2026_12_12/material/ARCHIVE.json) remained. The additions were the two studies above and a [selection study](https://doi.org/10.5281/zenodo.25115096). Of the 144, 134 matched the recorded ORCID and ten matched by name alone.

The [HDblast homepage](https://maldonado-research.github.io/HDblast/) matched its [source](https://github.com/maldonado-research/HDblast/blob/d9e039f1e61385d4cea65c8a1b2875d6b9bf1248/site/index.html) and linked the tensor edition. The follow-up was on the main branch. [The receipt](ARCHIVE.json) lists version IDs, eight public repository push times, hashes and the rate checks. The review covered public metadata, selected notes and saved tables. It did not rerun the tensor solvers.
