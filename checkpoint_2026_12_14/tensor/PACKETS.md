# When the wave crosses changes the energy at the turn

Use the [moving trajectories](PATHS.md) of the **exponential** reservoir with rate 100. Add a narrow, outward-moving tensor packet inside the dust at cutoff. The incoming matter pulse that set the two shells in motion is already over. The packet is a separate perturbation. Here we calculate the narrow-width limit at fixed angular degree, using the [characteristic derivation](DIAGNOSTIC.md). The analysis does not require a reflection coefficient at the dust.

![Two example radial paths in the exterior and three branches of the limiting static energy ratio](packets.png)

At left, the blue curve is the donor and the upper edge is the receiving wall. The green ray returns inside the donor before the wall turns. The orange ray reflects but is still between the shells at that instant. At right, each point corresponds to a different initial packet with the same initial energy. The ordinate sums the initial and final static energies on their respective slices separately and takes their ratio. A packet ending on the opposite side is measured using a different time generator. The change between the first two branches is sensitive to that clock choice.

## Calculation

Use $X(T)=x(R(T))$ and $A(T)=x(a(T))$. Specify the outward crossing time $T_*$ at the donor. The required initial position in the interior coordinate is $x_*=\chi(R(T_*))-T_i(T_*)$. If the ray reaches the wall at $T_w$ and crosses back inward at $T_d$, these solve
$$
T_w-A(T_w)=T_*-X(T_*),\qquad T_d+X(T_d)=T_w+A(T_w).
$$
With $T_b$ the turn time of the wall, use the following final packet centers $x_f$ and limiting energy ratios.

| At the turn | $x_f$ in the final region | Ratio |
|---|---|---|
| Back inside | $\chi(R(T_d))+T_i(T_d)-T_i(T_b)$ | $g_{\rm out}g_{\rm wall}g_{\rm in}$ |
| Reflected and between shells | $T_w+A(T_w)-T_b$ | $g_{\rm out}g_{\rm wall}$ |
| Still moving out | $T_b-T_*+X(T_*)$ | $g_{\rm out}$ |

Each factor is evaluated at its interaction event. In particular $g_{\rm wall}=(1-v)/(1+v)$ with $v$ evaluated when the packet hits the wall. The first case ends when $T_d=T_b$. The second ends when $T_w=T_b$. The open circles are one-sided limits. They do not describe a finite packet straddling an interface. The second and third branches meet because $v(T_b)=0$.

A separate check uses the absolute ray compression $|dx_*/dx_f|$. This follows from differentiating the launch and arrival labels, or from geometric transport of the packet widths. The [solver](packets.py) bisects monotone clock maps, then differences the start and finish coordinates at $T_*\pm10^{-6}$ within each branch. The factor formula uses instantaneous speeds instead. These calculations share the background interpolants.

## Measured grid differences

For the center launch, $T_b=0.68100449$. The transitions occur at $T_*=0.11320802$ and $0.41167734$. The fine grid gives these ranges, including the limiting endpoint values.

| Branch | Minimum sampled ratio | Maximum sampled ratio |
|---|---:|---:|
| Back inside | 1.012954 | 1.029036 |
| Reflected and between shells | 0.632064 | 0.992241 |
| Still moving out | 0.158000 | 0.632064 |

[Saved records](PACKETS.json) cover center, offset and orthogonal launches. Across these three, the absolute difference between the two calculations at interior nodes is below $3\times10^{-9}$ on the fine background with 500 intervals per branch. A second run uses the coarser background and 250 intervals. These extrema are sample values. The proof of gain and loss in [DIAGNOSTIC.md](DIAGNOSTIC.md) is a separate all-angle construction. Neither the calculation nor the proof supplies the response of an instrument, a finite-width waveform or a bound on nonlinear feedback.
