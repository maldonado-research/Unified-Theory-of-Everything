# What the newer HDblast calculations suggest testing

The [latest HDblast plasma study](https://doi.org/10.5281/zenodo.25224331) asks how much energy the assigned lepton count needs when only a particular decay and its inverse operate. Its [bound on accessible states][plasma] rules out some proposed histories for that isolated gas. Additional reactions can change the conclusion.

The analogous question for this shell is how much stored energy a given displacement **and** final force require. The [joint inequality](BUDGET.md) supplies that test. A particular choice of phases can support local contraction even though no quiet history with the specified displacement, energy, duration and variation can support that sign at the chosen readout. The proof here uses harmonic oscillator dynamics. The HDblast fermion occupation limit has no role in the shell equations.

## A second consequence for repeated frequencies

The [HDblast portal study](https://doi.org/10.5281/zenodo.25222231) identifies a [rank constraint][rank] on direct decay at exact mass degeneracy. An elementary counterpart holds in the shell. If several modes have the same frequency and start quiet, a single drive excites only the combination parallel to the vector of couplings. Even small splittings restrict how much energy can enter other combinations in a fixed time.

Indeed, in one such cluster write $w_j=\lambda_j^2$, $B=\sum w_j$, $p_j=w_j/B$, $F_j=\int_0^D h(s)e^{i\Omega_j s}\,ds$ and $\bar F=\sum p_jF_j$, using the [same clock and variation budget](BUDGET.md). The complex oscillator vector has entries $\lambda_j F_j$. Its energy orthogonal to the coupling vector is
$$
 2E_\perp=\sum_jw_j|F_j-\bar F|^2
 =\frac B2\sum_{j,k}p_jp_k|F_j-F_k|^2
 \le B M^2 D^2\operatorname{Var}_p(\Omega).
$$
The last inequality follows from $|e^{i\omega s}-e^{i\nu s}|\le s|\omega-\nu|$. Thus if each frequency in the cluster is within $10^{-8}$ of the same value, $B<101$, $M\le0.02$ and $D\le3.25$, then $E_\perp<2.2\times10^{-17}$. Such clusters occur when groups with equal nominal times and equal mode indices have small independent frequency errors. Distinct harmonics of a single group are much farther apart. The estimate does not restrict arbitrary initial excitations.

The [repeated bursts study](https://doi.org/10.5281/zenodo.25221041) tracks [a quantity monotone during expansion][retention] even when energy changes hands repeatedly. Its expansion assumption fails during contraction. The bounds here instead use the full variation $M$ of the local displacement and allow reversals.

## Scope of the comparison

The [public inventory](INVENTORY.json) includes all 189 version records returned by the exact Zenodo creator-name query across nine concepts at scan time. Of these, 179 carry the matching ORCID. Ten name-only matches remain unattributed. Since the [earlier inventory](../memory/INVENTORY.json), five versions were added, comprising the three HDblast studies above, [the finite memory edition](https://doi.org/10.5281/zenodo.25221373) and [a separate field study](https://doi.org/10.5281/zenodo.25221538). This is metadata coverage with selected full-text checks.

The same inventory records the public project pages and pinned GitHub revisions. The [Yang–Mills study][ym] separates the information preserved by a projection from evolution outside its range. The oscillator projection above is a direct finite-dimensional calculation. The AntiMatter, dark matter and dark energy, horizon response and faster-than-light repositories showed no revision change since the preceding inventory. Their hypotheses supply no additional term in the shell equations.

[plasma]: https://github.com/maldonado-research/HDblast/blob/4447e082fa0114a0555dbdb9da4656e4c70a8738/research/HDBLAST_PLASMA_20261215/bound.md
[rank]: https://github.com/maldonado-research/HDblast/blob/4447e082fa0114a0555dbdb9da4656e4c70a8738/research/HDBLAST_PORTAL_20261215/flavor.md
[retention]: https://github.com/maldonado-research/HDblast/blob/4447e082fa0114a0555dbdb9da4656e4c70a8738/research/HDBLAST_SEQUENCE_20261215/retention.md
[ym]: https://github.com/maldonado-research/Millennium-Prize-Problems/blob/ef7de905cfd5d50114601c6a39d0af5fc0f6029a/README.md
