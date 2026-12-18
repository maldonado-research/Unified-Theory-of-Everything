# Can a common drive lock the source clock in time?

Suppose the source receives a phase reference but starts with an independent, uniformly unknown phase. How rapidly can a smooth adjustment align it? In a model with **one continuously evolving phase**, even the best possible drive with bounded integrated phase sensitivity leaves a nonzero chance of missing any proper arc. There is a sharp finite-time bound.

This is an alternative preparation model. The [prescribed oscillator data](../emitter/ACTION.md) already encode a schedule. The [quantum clock](QUANTUM.md) instead supplies information through a measurement. Neither assumes this classical phase dynamics.

## Assumptions

Use a rotating frame with phase error $x\in\mathbb R/(2\pi\mathbb Z)$ and evolution

$$
 \dot x=f(t,x),\qquad
 |f(t,x)-f(t,y)|\le K(t)\,\mathrm{dist}_{S^1}(x,y),\qquad
 \Lambda=\int_0^{T}K(t)\,dt .
$$

The distance is the shorter angular separation in radians. Assume measurable time dependence, integrable $K\ge0$ and integrable $|f(t,0)|$. The clock may respond to the instantaneous phase error. The drive, the law and the target arc are fixed independently of the unknown initial phase. If a random common signal is used, assume these conditions and the uniform prior hold conditional on that signal. The deadline $T$ counts time **after** the drive can reach the source and **before** the source must fire. A constant change between proper and coordinate time changes rates inversely, leaving $\Lambda$ unchanged.

For an arc of fractional width $0<w\le1/2$, let $p$ be the probability of ending inside it. The arc may be one-sided, for example all delays from zero to a specified tolerance. The optimum obeys

$$
 \boxed{p\le
 \begin{cases}
 w e^\Lambda,&\Lambda\le \log(1/(2w)),\\[2mm]
 1-e^{-\Lambda}/(4w),&\Lambda\ge\log(1/(2w)).
 \end{cases}}
$$

### Proof and an attaining law

The phase flow is invertible and order preserving by existence and uniqueness forward and backward. Lift the two endpoints of the target arc to the line, separated by $2\pi w$, and follow both **backward**. Their oriented gap remains in $(0,2\pi)$ by uniqueness and periodicity. Its final backward size divided by $2\pi$ is the success probability, since initial phase is uniform. Denote the fractional gap after backward duration $s$ by $q(s)$.

The endpoint velocities differ by at most the Lipschitz rate times the **shorter** gap, so

$$
 q'(s)\le K(T-s)\min(q(s),1-q(s)),\qquad q(0)=w .
$$

Integrate after dividing by $\min(q,1-q)$. Growth up to $1/2$ costs $\log(1/(2w))$. Beyond that the remaining gap can shrink only exponentially. This gives the two branches, even if the gap sometimes decreases.

Center the phase coordinate on the desired arc. For $-\pi\le x\le\pi$ take the continuous periodic law

$$
 f(t,x)=-K(t)\operatorname{sign}(x)\min(|x|,\pi-|x|).
$$

It is Lipschitz, with a corner on each side of the origin. The backward endpoints stay symmetric and attain equality throughout. Smooth periodic convolutions with positive unit-mass kernels converging to a point preserve the Lipschitz bound and approach this success probability by continuous dependence. The antipode remains a difficulty even for an excellent drive. For the familiar sinusoidal law $f=-K(t)\sin x$, tangent half-angle substitution gives the centered success probability

$$
 p_{\sin}=\frac{2}{\pi}\arctan\left[e^\Lambda\tan(\pi w/2)\right] .
$$

A separate rate limit also matters. If $|f(t,x)|\le V(t)$, the endpoint speed difference cannot exceed $2V$. Consequently $p\le w+\pi^{-1}\int_0^T V(t)\,dt$. Both constraints can be imposed simultaneously by replacing the right side of the gap inequality with its minimum with $V(T-s)/\pi$. Clipping the attaining law to $[-V(t),V(t)]$ attains that scalar comparison by the same symmetry.

## Timing example

Use the [degree-20 timing convention](QUANTUM.md) with full period $2L=64b$ and window length $b/100$. Thus $w=1/6400$. The following values specify **integrated sensitivity** required for a desired success probability. The time available for preparation is a separate input.

| Desired success | Optimal Lipschitz drive | Centered sine drive |
| ---: | ---: | ---: |
| 50% | 8.07091 | 8.31247 |
| 90% | 9.68034 | 10.15520 |
| 99% | 11.98293 | 12.46598 |

For illustration, if the preparation time were only $b$, the mean $K$ for 99% would be at least $122.06$ times the nominal angular frequency $\omega=2\pi/(64b)$, rounded to two decimals. Even with unlimited phase sensitivity, a correction speed limited by $|f|\le\omega$ would give $p\le w+1/32=0.03140625$. The example makes it important to justify any weak-coupling approximation and to specify the actual advance notice.

If two clocks have independent uniform starting phases conditional on the common drive, and each responds only to that prescribed drive and its own phase, their conditional probability of both landing in specified windows is the product of the individual probabilities. A shared initial phase would change that calculation. Resets, observations used to change the law, stochastic phase diffusion, amplitude collapse and systems with extra states can also fall outside these hypotheses. The bound says nothing by itself about the residual expansion contrast after transmission.

[Check the endpoint flows, thresholds and rate cap](check_locking.py) · [Related oscillator models](SOURCES.md)
