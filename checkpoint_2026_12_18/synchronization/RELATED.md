# What must the source know about the orientation?

Two preparations can have identical energies and timing and still fail to cancel because the angular patterns point in different directions. Consider a single unknown rotation of a known pattern. In the ideal linear experiment below, reducing the root mean square (RMS) residual to **1%** requires at least **7.24822 bits of mutual information** before emission. With a finite record alphabet the sharp minimum is **182 possible records**. These are two different constraints on the same idealized experiment.

## A pair of modes with one unknown angle

On the unit three-sphere take the real and imaginary parts of $(x_1+i x_2)^\ell$, $\ell\ge2$, normalized separately. They are orthogonal scalar harmonics of the same degree. A rotation by $\varphi/\ell$ in the plane mixes them by phase $\varphi$. Assume that phase is uniform on the circle. The spherical linear response has the same known, nonzero time profile in both modes, so normalize it to unit norm in a fixed time window. Use both modes in the squared angular norm. In complex notation the quiet signal has coefficient $U=e^{i\varphi}$. The optimal cancellation would supply $-U$ times that profile.

Let $Z$ contain *all* classical information the source can use at the preparation deadline. In particular an [earlier common field](ANGLES.md) can make the orientation available without any new message. Grant the source perfect timing and the ability to generate any complex coefficient $-C(Z)$ with the right profile. Projection onto the two templates can only reduce the residual of a more general signal. This gives an optimistic test for a fixed open-loop preparation. A live controller with later data would need its own information set. The angle is spatial. This is a different error from [delaying the waveform](../emitter/TIMING.md).

## Gain chosen once or on every record

Write $m=\mathbb E[U\mid Z]$. Orthogonal projection gives
$$
 \mathbb E|U-C|^2=1-\mathbb E|m|^2+\mathbb E|m-C|^2 .
$$
Thus the best record-dependent gain and orientation give mean square error $1-\mathbb E|m|^2$. If only orientation can depend on the record, align with $m$ and use a constant gain $a\ge0$. The error becomes
$$
 1+a^2-2a\mathbb E|m|,\qquad
 a_{\rm opt}=\mathbb E|m|,\qquad
 D_{\rm fixed}=1-(\mathbb E|m|)^2 .
$$
The additional error equals $\operatorname{Var}(|m|)$. For instance, half the records might give no orientation and the rest might give conditional mean length $4/5$. Then the two mean square errors are $0.68$ and $0.84$. A record independent of the pattern gives $m=0$. Its best choice is silence, leaving the full quiet RMS. Forcing unit gain then raises the RMS to $\sqrt2$.

## Sharp information bound

The optimized law is the planar unit-radius case of [Dytso and Cardone's sphere rate-distortion calculation][sphere]. We give a derivation to track the gain constraint. Use natural logs initially and let $I_j$ be the modified Bessel functions. Put
$$
 L(r)=\sup_{\kappa\ge0}\{\kappa r-\log I_0(\kappa)\},\quad 0\le r\le1 .
$$
Compare the conditional law of $\varphi$ to a von Mises density proportional to $\exp(\kappa\cos(\varphi-\arg m))$ relative to the uniform prior. Nonnegative relative entropy gives
$$
 I(\varphi;Z)\ \ge\ \mathbb E L(|m|)\ \ge\ L\!\left(\sqrt{\mathbb E|m|^2}\right). \tag{1}
$$
For the second inequality, the optimizer for $0<r<1$ satisfies $r=I_1(\kappa)/I_0(\kappa)$. This ratio increases from zero to one because its derivative is the positive variance of the cosine and the density concentrates at zero angle. Then $dL(\sqrt w)/dw=\kappa/(2r)$ for $w=r^2$. The power series give
$$
 \frac r\kappa=\frac12\frac{\sum_{n\ge0} a_n/(n+1)}{\sum_{n\ge0} a_n},
 \qquad a_n=\frac{(\kappa^2/4)^n}{(n!)^2}.
$$
Differentiating in $\log\kappa$ gives the covariance of $n$ with $1/(n+1)$ under these normalized weights, which is negative. Thus $L(\sqrt w)$ is convex. Extend to the endpoints by limits, with $L(1)=\infty$.

Equality holds with $Z$ a uniform angle and the conditional law von Mises centered at $Z$ with one concentration for every record. This preserves the uniform prior and makes $|m|$ constant. Therefore **when optimizing the record law as well**, constant and adaptive gains can attain the same minimum information $L(\sqrt{1-\epsilon^2})$ for RMS $\epsilon\in(0,1)$. Compulsory unit gain instead requires $L(1-\epsilon^2/2)$, by Jensen with $\mathbb E|m|$. Divide by $\log 2$ for bits.

| RMS fraction | Optimized gain, bits | Unit gain, bits |
| ---: | ---: | ---: |
| 0.5 | 1.49926500 | 1.55355885 |
| 0.1 | 3.92270372 | 3.92451845 |
| 0.01 | 7.24822066 | 7.24823870 |
| 0.001 | 10.57018447 | 10.57018465 |

More generally, with at most $J$ nats of information and $\mathbb E|C|^2\le G$, let $r_J=L^{-1}(J)$ and $a=\min(\sqrt G,r_J)$. The sharp error is $1+a^2-2ar_J$. Indeed Cauchy–Schwarz bounds the cross term in magnitude by $2r_J\sqrt{\mathbb E|C|^2}$ by (1). The same construction attains this with amplitude $a$. The cap concerns the squared output coefficient. Converting it to a material mass requires a source model.

## How many distinguishable records?

Suppose the entire record takes at most $M$ values, including any available side information. The [circle quantization result][circle] gives the sharp error, allowing the gain to vary,
$$
 D_M=1-\left(\frac{\sin(\pi/M)}{\pi/M}\right)^2 .
$$
Here is a direct check even for randomized assignment. For a record of probability $p$ the unnormalized conditional first moment has magnitude at most $\sin(\pi p)/\pi$. Project onto the direction of that moment and assign the available probability to the arc with largest cosine first. Hence the contribution to $\mathbb E|m|^2$ is bounded by $w(p)=\sin^2(\pi p)/(\pi^2 p)$, with $w(0)=0$.

For $M\ge3$ the tangent at $p=1/M$ majorizes $w$ on $[0,1]$. On $(0,1/2]$ the sign of $w''$ is that of $(\sin t-t\cos t)^2-t^2\sin^2t$, $t=\pi p$. This is negative since $\sin t-t\cos t=\int_0^t u\sin u\,du\le (t^2/2)\sin t<t\sin t$. The slope at $1/3$ is positive, while $w$ decreases beyond $1/2$. Summing the tangent gives $M w(1/M)$. For $M=2$, $|\cos(\pi p)|\ge |1-2p|$ by concavity on the first half and symmetry, giving $w(p)+w(1-p)\le4/\pi^2$. One record means zero information. Equal arcs with their conditional mean vectors attain the bounds. The RMS falls from $0.01002079$ at 181 records to $0.00996573$ at 182.

These are all-trial ensemble errors for one unknown phase. They give no universal cost for a specified deterministic pattern, photon count, thermodynamic work or guarantee in the time sup norm. The finite alphabet count concerns a single preparation. A mutual information in bits alone does not prescribe a message length.

## Paying for timing and orientation together

Consider a separate **source** benchmark. Let the target be a tensor product of the real unit angular pair $(\cos\varphi,\sin\varphi)$ with a real unit template translated by a uniformly unknown time phase $\theta$. Use the full period and the component norm of the [quantum clock calculation](QUANTUM.md). Require a product prior, an $M$-valued angular record, and a separate $D$-level clock with independent readout, so the posterior factors given the two records. Allow a single translated, rotated template with a gain depending on both records. There is no coherent transfer. Then the sharp squared source RMS is
$$
 D_{\rm joint}=1-\lambda_D^2\left(\frac{\sin(\pi/M)}{\pi/M}\right)^2 ,
$$
where $\lambda_D$ is the largest eigenvalue for the temporal power spectrum in that calculation.

Indeed the conditional template correlation is a product of the two conditional correlations, of absolute value at most $|m|\lambda_D$. The optimal squared error for each outcome is bounded below by $1-|m|^2\lambda_D^2$. Average and use the finite-record bound. Equal angular arcs and the optimal covariant clock measurement attain equality with a constant gain. In this product model an information cap of $J$ nats on the angular record replaces the sinc by $r_J$. Neither result presumes that the orientation and timing of a physically constructed source must be independent.

For a pure fundamental tone $\lambda_D=\cos(\pi/(D+1))$. Separate 1% targets need at least 314 clock levels and 182 angular records. Taking both separate minima together gives **1.40986%**. As a design comparison minimize the product $DM$ of these two resource counts for joint 1% RMS. Its minimum is **113730**, attained with $D=446$ and $M=255$. The [check](check_related.py) enumerates all possible improvements using monotonicity. This product gives no energy or memory cost without a hardware model.

As a second illustration, use the sampled degree-20 temporal spectrum from the clock test as a factor in this separable benchmark. The reported 32768-level sine trial has timing RMS below $0.009769$. Combining it with 850 equal angular records and resizing the gain gives joint RMS below $0.0099994$. This sufficient example uses the retained spectrum. It does not infer a receiver error from a stress norm.

## Cross-project evidence and scope

On 18 December 2026 UTC the [inventory](INVENTORY.json) recorded two public Zenodo searches for all versions under the exact creator name from 19:53:35 to 19:54:25. Page sizes 20 and 25 returned the same **210 distinct versions in nine concepts**. A separate ORCID query ending at 19:54:42 returned exactly the 200 identifiers matching the ORCID in the name results. The ten name-only matches remain unattributed. A latest-only search at 19:58:22 confirmed the nine concept representatives. Compared with the [previous search](../emitter/INVENTORY.json) three versions joined the index, [mobile pairs](https://doi.org/10.5281/zenodo.25394712), [internal clocks](https://doi.org/10.5281/zenodo.25395417) and [collision energy](https://doi.org/10.5281/zenodo.25395571). The mobile-pair record had already been checked directly after the previous search.

The review covered version metadata, descriptions of the additions, selected GitHub texts and public pages for [HDblast](https://maldonado-research.github.io/HDblast/), [pairs](https://maldonado-research.github.io/HDblast/pairs/) and [Unified Theory](https://maldonado-research.github.io/projects/unified-theory-of-everything/). The inventory identifies the checked commits, files and page hashes. It does not represent a full-text review of every archive. Of seven main branches checked at 19:52:46–19:52:54, HDblast advanced four commits and Unified Theory two since the prior snapshot.

* HDblast's [radial stress calculation][stress] leads directly to a [bound on stationary energy in the AdS core](RADIAL.md). In the separate [collision study][variation], the matched and detuned bound-channel probabilities at the center coupling are 31.5110% and 0.0103%. Uniformly varying the coupling parameter $q$ over a ±1% interval gives 15.8818% and 15.7198%, while total excitation stays near 47.7058%. This motivates tracking the record available on each trial and the ensemble used for gain optimization. No collision probabilities enter (1).
* The [black-hole clock study][clocks] illustrates the loss of phase information when only power is measured. Here the two-mode power is exactly independent of orientation. The Millennium Prize Problems summary's conditional covariance calculation also motivates keeping the variation lost in averaging. The other three summaries (DMDE, AntiMatter and faster-than-light) offered no preparation law for this setup. None of these comparisons establishes a common physical mechanism.

[Offline numerical checks and inventory consistency](check_related.py)

[sphere]: https://arxiv.org/abs/2401.04248
[circle]: https://arxiv.org/abs/1809.08364
[variation]: https://github.com/maldonado-research/HDblast/blob/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_CAPTURE_20261218/variation.md
[stress]: https://github.com/maldonado-research/HDblast/blob/fd352f8cd7a4654dcac07f0f0f927424738a8162/research/HDBLAST_RADIAL_STRESS_20261218/pressure.md
[clocks]: https://github.com/maldonado-research/black-holes-hrf/blob/5c10debdc1c18c67eb70d5489cccaa7fec16b810/research/exterior/README.md
