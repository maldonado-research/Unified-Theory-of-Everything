# The two moving shells through the first turn

We compared the returning wave from pressureless dust with propagation through the same region filled by continued exterior vacuum. The incoming pulse, the receiving material and the exterior mass are identical. The magnitude of the acceleration response decreased in all four examples. These are derivatives of the local acceleration at zero expansion with respect to a small initial marker pattern. They are not changes in the background acceleration.

| Angular degree | Continued vacuum | Moving dust | Relative change in parts per million |
|---:|---:|---:|---:|
| 2 | −0.023275093 | −0.023274903 | −8.149 |
| 12 | +1.7107518 | +1.7107367 | −8.804 |
| 20 | −8.8228170 | −8.8227779 | −4.433 |
| 48 | −50.889957 | −50.889851 | −2.083 |

The last column is $10^6(D/V-1)$ using the dust and vacuum responses $D,V$. For example at a positive degree-20 peak with initial contrast $10^{-7}$, the difference between the two **linear** corrections is about $+3.91\times10^{-12}$ in model units. The uniform acceleration is about $0.00380862$. Nonlinear terms have not been bounded at this scale.

Other quantities at the local turn respond differently. In the next table the entries are the **dust calculation**. Each parenthesis gives the same signed relative change in parts per million against its matched vacuum comparison.

| Degree | Total density | Fractional material density | Proper time shift |
|---:|---:|---:|---:|
| 2 | −0.0001298413 (+1.51) | −0.4350541 (+3.42) | +0.6732001 (−72.05) |
| 12 | +0.0009693236 (−6.52) | +0.8495410 (+45.03) | −87.82968 (−31.36) |
| 20 | −0.001961180 (−4.19) | −0.8203105 (+82.03) | +220.72771 (−20.23) |
| 48 | −0.002004202 (−1.71) | −161.01768 (−1.84) | −7801.7593 (−1.84) |

## Initial data and geometry

Use the [central launch and marker variation](../pulse/TRANSFER.md), including rate-100 exponential response, the same harmonic normalization, and the same event-time and lapse corrections to observables. Both bulks and the donor perturbation start quiet. Continue the donor as pressureless dust immediately after the last emission. No additional incoming data are supplied. The return includes all paths resolved by the numerical evolution through the first turn, including repeated scattering. The [front calculation](RECEPTION.md) treats the onset separately.

March in receiver proper time $t$ along outgoing rows $U=U_w(t)$ in the annulus. Each row intersects the dust at proper time $\sigma(t)$. Put $b_j=R\beta_j$, $k=-dR/d\sigma>0$ in [the donor convention](DONOR.md). Starting at $R_e$ from the [last direct ray](../../checkpoint_2026_12_14/tensor/PATHS.json), solve
$$
 \sigma'=U_w'(b_o-k),\quad R'=-k\sigma',\quad V_{i,d}'=\sigma'/(b_i+k),
 \quad V_{o,d}=U_w+2x_{*o}(R),\quad U_{i,d}=V_{i,d}-2\arctan R .
$$
Here primes differentiate with respect to $t$. The interior advanced coordinate starts at zero. All relevant radii lie away from the center and horizon by the [causal bounds](GEOMETRY.md). The integrated last contributing radius agrees with the earlier static-time ray calculation within $10^{-7}$. The background is integrated with DOP853, splitting at the seven events of the pulse calculation.

## Integrating one row

Store $P=\partial_V\Phi$ on columns of fixed advanced coordinate. Write $Q=\partial_U\Phi$ and $W=\mathcal V/4$ on each side. The exterior columns have labels $V_w(t_j)$ and the interior columns $V_{i,d}(t_j)$. At each step the following calculation supplies the new endpoints.

1. Interpolate $P_o$ at $V_{o,d}$ on the two enclosing columns. Only one extra column on the inner side of the cut is used. Before the first exterior column is crossed the datum vanishes by causality. The grid satisfies $V_{o,d}(t_j)<V_w(t_{j-1})$.
2. The [interface equations](DONOR.md) give the inward derivative $P_i$ without requiring the incoming $Q_i$. Recover $\Phi_i$ by integrating $P_i$ backward from $2y_i/\sqrt R$ at the donor. The returning derivative at the dust is $Q_i=-\int_0^{V_{i,d}}W_i\Phi_i\,dV_i$ from the quiet initial ray. In the pure AdS region $4W_i=(1+r^2)[(\ell(\ell+2)+3/4)/r^2-1/4]$.
3. Solve for all five donor rates, storing $j/\rho$ as the fifth state. The exterior output gives $Q_o$ at the dust. Add the integral of $P_o$ from the dust trace to get $\Phi_o$ and subtract the integral of $W_o\Phi_o$ from the outgoing derivative to get $Q_w$ at the wall.
4. Use trapezoidal quadrature, including the fractional first exterior panel. If the last panel has width $h$ and $\widehat Q$ is computed with the new $P_w$ temporarily zero, then $Q_w=\widehat Q-W_w h^2 P_w/4$. The wall equation gives $V'_w P_w=U'_w Q_w+c$, where $c=(\dot Y|_{Q_w=0}-GHY)/g$. Solve this scalar linear equation directly.
5. Advance the stored derivatives at fixed $V$ by $P'=-U'W\Phi$ and the donor by its five equations with the factor $\sigma'$. Use an Euler predictor and trapezoidal corrector. Use four Runge–Kutta stages for the wall variables, interpolating the incident derivative linearly to the midpoint from the predicted endpoint. Recompute both endpoints on the corrected row. Overall second-order convergence is expected for resolved smooth data.

In the control the two regions have identical mass, time and potential. The shell jumps vanish, and an artificial cut at the same trajectory tracks one smooth wave. The fifth variable decouples. This gives the same problem as the independent [Chebyshev calculation](../pulse/PYTHON.md), with the two characteristic directions interchanged in the numerical method.

## Checks and limitations

Run `python check_solver.py` and `python coupled.py` from this directory with the [pinned dependencies](../../requirements.txt). The [saved outputs](RETURN.json) contain all 24 runs on 1,891, 3,783 and 7,567 time panels. The transfer interval uses the union of equal time and equal field grids. The [solver](coupled.py) checks the following quantities.

- The largest relative difference of a finest vacuum control from the earlier Python solution over the four tabulated outputs is below $7\times10^{-8}$.
- Compare **paired differences** $D-V$ across grids. Middle and fine values differ by less than 0.48% of the fine difference over all 16 comparisons. For acceleration alone the largest discrepancy is below 0.022%. The changes from coarse to middle are about four times the changes from middle to fine.
- On the finest grid the wall junction residual stays below $4\times10^{-13}$ and the material balance residual below $4\times10^{-12}$. The independently integrated exterior trace at the wall and interior trace on the initial ray have absolute discrepancies below $2.3\times10^{-10}$ and $5\times10^{-11}$. The largest wall master amplitudes range from $2.18\times10^{-5}$ to $2.86\times10^{-3}$.
- A separate [check](check_solver.py) applies a unit step to the numerical dust equations at three radii and recovers the analytic first two coefficients after accounting for the potential contrast and the moving diagonal. An exact complex wave in pure AdS tests the interior marching rule with nonzero data on a prescribed moving curve.

The grids provide empirical checks on discretization. They do not enclose the errors. The leading powers at the first ray come from analytic calculations. Subtraction of the two numerical solutions arbitrarily close to onset would lose precision. The exponential material response and quiet initial data remain assumptions. A different donor after emission, independent interior waves, finite oscillator memory or a finite marker contrast could change these results.
