# Can a small displacement start the transfer early?

In the [volume rule](MODEL.md) the starter responds to a density threshold. A second term depends directly on field position. With no reserved interval, a small offset can turn on that second term while the density is still below threshold. Reserving the first 4% of the interval for the starter prevents early transfer within a calculable energy range.

![Eight of fifteen tests crossed the field interval early without a guard. With the guard all fifteen reached the density threshold first.](trigger.png)

## A dynamical bound

Take $g=0.04$ and $W=0.00004$. When the gate is closed and $\phi<gW$, both contributions to the coupling vanish. Then

$$
\frac{d}{dt}(V+u^2/2)=-(\gamma+3H)u^2 .
$$

If $\gamma+3H\ge0$ until the gate opens, a state starting below $gW=1.6\times10^{-6}$ with scalar energy strictly less than $V(gW)>6.77\times10^{-8}$ cannot reach the main coupling before that moment. This is a first-crossing argument. It gives no guarantee that the gate will open or that a perturbed shell will bounce.

## A static comparison

Freeze the volume at $M=1$, set the initial store amplitude to 0.161 at $\phi=0$ and suppress dissipation, input and the starter. Write $v=[(\phi/W-g)/(1-g)]_0^1$ and $G=0.161v^3(10-15v+6v^2)$. Integrating $dx=-G'(\phi)d\phi$ gives the change in potential plus store energy

$$
U(\phi)=V(\phi)+\tfrac12(0.161-G)^2-\tfrac12(0.161)^2 .
$$

| Reserved fraction | First positive maximum, field position | Height above zero |
|---|---|---|
| 0 | $(4.3629,4.3630)\times10^{-9}$ | $(1.6812,1.6813)\times10^{-13}$ |
| 0.04 | $(1.6806,1.6807)\times10^{-6}$ | $(7.2387,7.2388)\times10^{-8}$ |

[Exact polynomial root counts](test_pretrigger.py) bracket the first maximum and exclude crossings of either stated energy level within its position interval. Before the reserved interval ends $U=V$ increases for positive field. The ratio exceeds 430,000 for this **static barrier**. No such factor is inferred for dynamical stability or probability.

## Matched numerical tests

At cutoff use the center, offset and orthogonal volume launches with zero bath exchange. Keep $a,H,\mu,D,\rho$ and total energy fixed. Give the field an offset of 0.01, 0.1, 0.5, 1 or 1.5 millionths of a field unit at zero velocity and replace $x$ by $\sqrt{x^2-2V(\phi)}$. Stop at the first of $\phi=W$ or $D/M^2=z_0$. The first event measures completed passage through the transfer interval, so a small partial transfer could go uncounted.

Without the reserved interval the center and offset cases crossed early at the three largest displacements and the orthogonal case at the two largest. With 4% reserved, the gate came first in all fifteen. Two resolutions agreed on the event order and within $10^{-9}$ on each event time. These deliberately selected offsets carry no statistical weights. The test ends before the subsequent climb.

Run `python test_pretrigger.py` to replay both checks. [The figure script](figure.py) reproduces the chart with Matplotlib.
