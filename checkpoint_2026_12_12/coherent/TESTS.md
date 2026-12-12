# What happens when capture and damping compete?

All entries below are calculations in [the model](MODEL.md). These are exploratory parameter choices. Rates, delays and thermal coefficients have no conversion to laboratory units. The grid was chosen during model development, and counts across it have no statistical interpretation. See [TURN.md](TURN.md) for a separate sufficient theorem with a different damping law.

![Each constant-damping case expands through time 120 for caps 80 and above on the grid. At thermal cap 500 only the offset pulse turns, then contracts again.](capture.png)

## Numerical definitions

We use $\alpha=\alpha_0+\lambda(\alpha_1-\alpha_0)$ with $\lambda=-1.5,-1.25,\ldots,2.5$. Center means 0, offset 1. The [launch and release code](receiver.py) integrates the donor rapidity, wall density and the accumulated square of the unmatched input with DOP853, repeating at finer tolerances. [Independent code](receiver_independent.py) uses Radau, donor velocity, comoving energy and a separately coded potential. No postprocessing reset to a square-root solution for $H$ is needed. The two codes use the same physical equations and parameters.

We count the first upward crossing of $H=0$ as a turn. A subsequent downward crossing ends the temporary expansion. For a failed crossing we follow contraction to $a=\sqrt{2\mu}$, below which the acceleration equation precludes a bounce. A short climb stops the run at the first reversal of the scalar below the barrier. We make no long-time classification of those stalls. Expanding through time 120 only describes the computed interval. Time starts at the individual donor cutoff. The [figure script](figure.py) reads [the numerical table](RECEIVER.json).

## Capture and delay

| Quantity | Center | Offset |
|---|---:|---:|
| Ideal fraction required, approximately | 0.945309 | 0.945311 |
| Barrier fraction required, approximately | 0.971309 | 0.971314 |
| Accessible at cap 60 | 0.982158 | 0.977214 |
| Accessible at cap 100 | 0.998050 | 0.995944 |
| Latest ideal time to start at cap 100, exclusive | 0.20348 | 0.19532 |
| Actual turn, cap 100, constant drag, immediate | 4.01289 | 3.90251 |

At cap 60 both pass the necessary tests yet stall. At cap 100 with constant drag all 17 turn between 3.66832 and 4.08897 and are expanding at 120. Changing the rotation rate from 5000 to 1000, 2500 or 10000 preserves both reference turns. Delaying the start by 0.05, 0.10, 0.15 or 0.20 instead gives no turn in either reference case. The [ideal deadline](GATE.md) allows optimally favorable pressure after conversion. An actual receiver spends some of that budget climbing the potential. Removing friction at caps 100, 500 and 800 also eliminates the turn for both pulses.

## A thermal seed changes the outcome

At cap 500 the thermal prescription $\gamma=500\rho^{3/4}$ leaves only 0.477 and 1.095 parts per million respectively in the bath at cutoff. Both energies are positive and were evolved from zero during writing. The center contracts through the limiting radius at time 20.72769. The offset turns at time 9.06760 with $a=4.53062$ and starts contracting again at 19.00783 with $a=4.54669$. Exchanging just the two **fractions**, keeping each starting geometry and total energy, transfers the temporary turn to the center (9.08901 to 18.54945) and eliminates the offset turn. This is a counterfactual preparation, separate from the capture dynamics.

At cap 400 both thermal trajectories are still expanding at 120. At 800 neither turns. Maximizing the coherent fraction can reduce the initial drag enough to lose the bounce. Increasing a hardware limit does not make a previously feasible lower coupling unavailable.

## Locating the boundary

Let $q=10^6(1-\eta)$ at fixed total launch state. The [local calculation](check_contact.py) solves for a stationary maximum of $H$ touching zero after the rotation. At a simultaneous zero of $H,\dot H$, differentiation gives
$$
\ddot H=2(1+e)u(3V'+\gamma u).
$$
The table uses two resolutions, numerical differentiation and neighboring probes of the peak. The [cap test](check_contact_caps.py) independently evolves the incoming pulse near each transition. It finds opposite signs of the maximum in each cap bracket. Locating a maximum avoids relying on a sign change at a sampling node during a very short expanding interval.

| Input | Contact $q_*$ | Time | $\ddot H$ | Cap bracket |
|---|---:|---:|---:|---:|
| Center | 0.736214 | 11.12344 | −0.00008791 | 464.004–464.005 |
| Offset | 0.727422 | 11.12324 | −0.00008791 | 536.278–536.279 |

For $\delta=q-q_*>0$, the quadratic expansion of $H$ gives a leading duration $\sqrt{-8(\partial_q H_{\rm peak})\delta/\ddot H}$. Reducing $\delta$ from 0.001 to 0.00025 changes the measured duration from 0.32565 to 0.16275 at center and 0.32708 to 0.16346 at offset. These local tests resolve a temporary turn. They give no global count of transitions or interval-certified cap values.

## Reproduction and errors

The independent launch checks 153 fractions, 17 pairs of thresholds and 18 delay limits. The release comparison covers 51 main trajectories and 20 controls. In the development replay absolute discrepancies were below $2\times10^{-9}$ for efficiency and deadlines, $2\times10^{-7}$ for turn time and $10^{-6}$ for stopping time. Final radii agreed within $10^{-7}$ relative. DOP853 launch residuals in $H^2$ were below $2\times10^{-16}$ and the comoving energy imbalance below $10^{-13}$. Floating point diagnostics are implementation checks. They do not bound all trajectory errors.

[The two-input study](FIXED.md) checks another 34 releases with shared wall-time controls. [The donor-clock test](TWO.md) samples the staged construction. These comparisons use different laws and should be kept separate.
