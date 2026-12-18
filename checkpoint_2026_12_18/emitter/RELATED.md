# How much correlation must a dilute pair source prepare?

The [HDblast donor calculation][selection] distinguishes the chance of a transition **given two donors** from the chance of preparing both donors. In the specified single cell only the two-donor sector can excite a propagating chain mode, even though one donor can produce particles. The [latest mobile-pair calculation][mobile] also illustrates that selecting the outgoing direction can change the inferred correlation. An unconditional preparation law must be specified before any such selection.

For the [earlier gas calculation][gas], a regular binary Boltzmann operator on a factorized population of size $\delta$ acts at order $\delta^2$ over a fixed time. Could a *different* model use rare but synchronized pairs to get an order-$\delta$ response? The following test quantifies one extra assumption this would require. It applies to a classical ensemble of occupied slots with random phases. The deterministic internal clocks of the emitter are a separate construction. We do not assume that those clocks are drawn from this ensemble.

## An exact two-slot bound

Let each of two slots be occupied with marginal probability $0<p<1/2$. An occupied slot has a phase on the circle. Take as reference $Q$ two independent slots with independent uniform phases when occupied. Fix the desired phase offset in advance. The tolerance is $\eta$ radians to either side, with $s=\eta/\pi\in(0,1)$. Let

* $j$ be the probability both are occupied,
* $t$ be the probability both are occupied **and** the phase difference meets the tolerance.

At fixed marginals, the four occupancy probabilities are $(1-2p+j,p-j,p-j,j)$, with $0\le t\le j\le p$. Call this vector $u_j$. The independent occupancy vector is $u_{p^2}$. Write $D$ for relative entropy with natural logarithms and $d$ for its binary version. For any preparation $P$ with $j>0$,
$$
 D(P\Vert Q)\ \ge\ D(u_j\Vert u_{p^2}) + j\,d(t/j\Vert s).
$$
The first term is the mutual information of the occupancy indicators. The second measures additional phase selection. To prove the bound, split both laws into five classes by separating the doubly occupied event into accepted and rejected phases. The chain rule gives the divergence of these class probabilities plus a nonnegative mean of within-class divergences. Taking the reference conditional distribution within each class gives equality. Rotation by a common angle preserves the acceptance criterion, so this optimum even preserves each occupied slot's uniform phase marginal. If $j=0$, drop the phase term.

### When only the synchronized fraction is specified

Suppose the aim is to obtain **at least** $t$ synchronized pairs per trial on average, with $sp^2<t<p$. The optimum has exactly that probability. Any excess can be reduced to the target by mixing with $Q$, strictly lowering a finite positive divergence by convexity. The least possible divergence is the preceding right side at the unique $j\in(t,p)$ satisfying
$$
 (j-t)(1-2p+j)=(1-s)(p-j)^2 .
$$
Indeed, differentiating the five-class divergence in $j$ gives the logarithm of the ratio of the two sides. It increases strictly from minus infinity to plus infinity. For $t\le sp^2$ the reference already suffices.

For example, take $p=1/10$, $s=1/4$ and $t=13/272$. Independent preparation succeeds with probability $1/400$. The optimum has $j=1/20$ and accepts a fraction $65/68$ of occupied pairs. The minimum is about **0.120515505 nats per trial**. The [offline check](check_related.py) constructs the full joint distribution with four discrete phase labels and equality of labels as the acceptance rule. This gives the same five-class probabilities and minimum as the continuous example. It checks the marginals, the stationary equation with rational arithmetic, and the divergence against alternative couplings.

## What survives dilution?

If $j/p\to\alpha$, then
$$
 \frac{D(u_j\Vert u_{p^2})}{H(p)}\ \longrightarrow\ \alpha,
 \qquad H(p)=-p\log p-(1-p)\log(1-p).
$$
Indeed $D(u_j\Vert u_{p^2})=j\log(1/p)+O(p)$ uniformly for $0\le j\le p$, by inserting $j=ap$ and using boundedness of $a\log a$ on $[0,1]$. At fixed $t/j=r>0$ and $s=p^\beta$ with $\beta>0$, the sharp bound at prescribed $j$ divided by $H(p)$ tends to $\alpha(1+r\beta)$.

More directly, prescribe only $t=\kappa p$ with $0<\kappa<1$ and $s=c p^\beta$ with $0<c<1$ and $\beta\ge0$. The sharp minimum obeys
$$
 D_{\min}=\kappa(1+\beta)p\log(1/p)+O(p).
$$
Keeping only the accepted event gives the lower bound $d(t\Vert sp^2)$. Taking $j=t$ gives an upper bound $D(u_t\Vert u_{p^2})+t\log(1/s)$. Both have the stated leading term. The result also holds for $c=1$ when $\beta>0$.

Thus a fixed number of trials with bounded output per accepted pair cannot give a linear mean response at a relative entropy budget $o(p\log(1/p))$ if all other trials give zero. A preassociated pair treated as a single prepared species changes the population model. Neither its formation nor its stress conservation follows from the occupancy law. Perfectly sharp phase locking with positive probability is singular relative to the continuous independent reference. This comparison measures statistical preparation in nats. It assigns no universal energy cost to a deterministic oscillator, and it does not calculate a gravitational radiation amplitude.

## Public records and scope

The [inventory](INVENTORY.json) records two public Zenodo searches by name on 18 December 2026 UTC, from 18:50:48 to 18:51:00 and from 18:53:00 to 18:53:12. Different page sizes gave the same **207 distinct versions across nine concepts** for the exact creator name. Of these, 197 matched the listed ORCID. A separate ORCID search at 18:55:19–18:55:32 returned exactly those 197 version identifiers. Ten name-only matches remain unattributed.

We compared identifiers with the [previous snapshot][previous] and examined selected research texts. The seven additions cover [particle sharing](https://doi.org/10.5281/zenodo.25247511), [the wave source](https://doi.org/10.5281/zenodo.25248996), [scattering energy](https://doi.org/10.5281/zenodo.25249393), [reservoir memory](https://doi.org/10.5281/zenodo.25251113), [switching work](https://doi.org/10.5281/zenodo.25253009), [internal-chain escape](https://doi.org/10.5281/zenodo.25254481) and [independent environments](https://doi.org/10.5281/zenodo.25256720).

The [HDblast pairs page](https://maldonado-research.github.io/HDblast/pairs/) and [Unified Theory overview](https://maldonado-research.github.io/projects/unified-theory-of-everything/) were accessible. HDblast's GitHub link to Zenodo record 25394712 lay outside both search results. The public record page and API returned HTTP 404 at 18:52:42 UTC. At 19:15:17 UTC a direct API recheck confirmed the public [HDblast report](https://doi.org/10.5281/zenodo.25394712) and its matching ORCID. This additional record is separate from the earlier search counts. Its energy accounting makes a concrete distinction between the energy carried by the passing particle and the energy supplied by prepared donors. Here, too, changing the oscillator phases at fixed total energy and increasing the energy in the active oscillators are distinct experiments. We make that distinction in the [timing test](TIMING.md). The two models do not share a microscopic mechanism.

Seven main branches were rechecked at 18:53:05–18:53:08 UTC. HDblast and Unified Theory advanced since the previous snapshot. HDblast's [work accounting][work] and [current balance][current] give a useful warning about energy stored in an interaction. A separately measured channel energy need not equal the net energy transferred. The other five branches were unchanged. The [black-hole clock study][clocks] highlights the loss of distinguishability under propagation. The Millennium Prize Problems, AntiMatter, faster-than-light and DMDE summaries provided no microscopic emission law for this setup. No scattering probabilities, Kerr transfer coefficients or external cosmological data enter the bound.

[selection]: https://github.com/maldonado-research/HDblast/blob/149dee490270d791208d6ca2903176e716895ca0/research/HDBLAST_PARTITION_20261215/selection.md
[mobile]: https://github.com/maldonado-research/HDblast/blob/149dee490270d791208d6ca2903176e716895ca0/research/HDBLAST_PAIRS_20261218/mobile_two.md
[gas]: https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/2766f84053a92fe69d14be4860c89ff23827ffbb/checkpoint_2026_12_15/incident/KINETIC.md
[previous]: https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/2766f84053a92fe69d14be4860c89ff23827ffbb/checkpoint_2026_12_15/incident/INVENTORY.json
[work]: https://github.com/maldonado-research/HDblast/blob/149dee490270d791208d6ca2903176e716895ca0/research/HDBLAST_BAND_20261215/lattice.md
[current]: https://github.com/maldonado-research/HDblast/blob/149dee490270d791208d6ca2903176e716895ca0/research/HDBLAST_PARTITION_20261215/cross.md
[clocks]: https://github.com/maldonado-research/black-holes-hrf/blob/5c10debdc1c18c67eb70d5489cccaa7fec16b810/research/exterior/README.md
