# Keeping the original cutoff stores in a prescribed preparation

There is a second version of the [energy adjustment](FILL.md) that preserves the initial $X,d,r_0$ of the [guarded writer](../pulse/MARKER.md) point by point. It keeps the same total marker count and uses the angular shape in [the mass calculation](MASS.md). This is a control calculation on material worldlines. It requires an external hold on the field even after the trigger opens, followed by a prescribed drive. It does not give a free history or a spacetime connecting the endpoints.

Use the physical stores from cutoff and scale the labels by the local count as in [the label bounds](../reach/LABELS.md). The shape factor $m$ lies in $[.99,1.01]$. Indeed $Q_2$ ranges from $-1/3$ to one, and concavity bounds $\langle (1-.01Q_2)^{3/4}\rangle$ from above by one. For a lower bound use $(1-y)^{3/4}\ge 1-3y/4-y^2$ on $|y|\le .01$ by Taylor's theorem, giving at least $.9999$. The passive loading argument depends only on this range of $m$ pointwise. Hence
$$
 .1597<X_0<.1626,\qquad 0\le d_0+r_0<.0000595 .
$$

**Waiting.** Keep the field at zero, hence the oscillators quiet, for a variable proper time $T\in[.011,.65]$. With $\lambda=.01$, the store just before the drive is $X_w=X_0e^{-\lambda T}>.158$, and $d_w=d_0+(X_0^2-X_w^2)/2$. The gate is saturated since $d_w\ge\lambda T(.158)^2>.0000026$. During the wait the prescribed clock can interpolate positively between its cutoff value and the clock at lag three of the seven-term drive, for instance by interpolating its logarithm. No gravitational constraint on this clock is assumed.

**Transfer.** Start the seven-term drive at lag three. Fix its clock and shape independently of $T$. Over the first $.1$ conformal units the proper duration $h$ is below $.105$. As in [the earlier preparation](../reach/MOMENTS.md), the saturated transfer impulse $J$ starts at zero, stays between $-.0008$ and $.162$, and ends at $J_f=.162$. All remaining evolution has zero transfer coefficient, including the added window in [FILL.md](FILL.md). During transfer use proper time $t$ measured from the end of the wait. Then
$$
 \dot X=-\lambda X-\dot J,\quad \dot Q=-X\dot J,\quad Q=X^2/2+d+r_0 .
$$
Since $X+J$ relaxes toward $J$, its range is bounded by the extrema of $J$ and $X_w$. Hence $|X|<.164$. Differentiating $Q+X(J-J_f)+(J-J_f)^2/2$ gives the exact identity
$$
 Q_{\rm end}=d_w+r_0+(X_w-J_f)^2/2
      +\lambda\int_0^h X(t)(J_f-J(t))\,dt .
$$
The last term has magnitude at most $.01(.105)(.164)(.1628)$, regardless of the number of oscillations.

At $T=.011$ this gives $Q_{\rm end}<.000094$ since $|X_w-J_f|<.0024$. At $.65$ even $d_w>.000162$. The final label is strictly increasing in $T$. Indeed $Q$ is constant during waiting and $\partial X(t)/\partial X_w=e^{-\lambda t}$ during the drive. Differentiating the identity in $T$ gives
$$
 \frac{dQ_{\rm end}}{dT}
 =\lambda X_w\left[J_f-\lambda\int_0^h e^{-\lambda t}(J_f-J(t))\,dt\right]>0.
$$
There is a unique waiting time for $Q_{\rm end}=.00012$ at each point. Continuity follows from continuous dependence of these integrals and the strict crossing. No analyticity of the earlier clock or waiting time is needed.

**Release.** Choose the added window amplitude as before, now with $E_{\rm target}=c^4R-.00012$ between $.00025$ and $.00032$. All earlier estimates on that amplitude still hold. The entire window lies after transfer. The reduced post-shoulder data $Q$, field and oscillator pairs are analytic in position and independent of the selected waiting times. Only these reduced data enter the local free construction. Every advected radiation label has kept its original value. The larger $Q$ is consistent with the earlier small-label bound because transfer is delayed. The energy source for holding and driving the field remains external.

[Arithmetic and identity checks](check_wait.py)
