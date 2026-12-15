# From a kernel discrepancy to a turn observable

**Fixed-degree result.** In the quiet [marker experiment](../pulse/TRANSFER.md) with the [moving dust donor](../return_wave/DONOR.md), fix a launch, an angular degree $\ell\ge2$ and a reference kernel $K_*$. Use the exponential at rate 100 or the infinite alternating image train of a fixed mixture of the [allowed groups](../../checkpoint_2026_12_14/net/SPECTRA.md) without detuning. Measure a nearby kernel by
$$
 \epsilon=\sup_{0\le z\le4.2}
 \left|\int_0^z(z-y)(K-K_*)(y)\,dy\right| .
$$
For sufficiently small $\epsilon$, the changes of the **actual first-turn time** and of the four **linear marker responses at their own turns** are at most $C_\ell\epsilon$. These are the total density, fractional material density, proper time shift and local acceleration in [the comparison](../return_wave/NUMERICS.md). The constants can depend strongly on the reference, the launch, the harmonic and the chosen initial normalization. With a common kernel bound they can be chosen independent of the number of internal modes and of the largest frequency.

In particular for unshifted finite truncations at fixed group times, each of these quantities converges to its image-train value at least as fast as $O(\sum_i\alpha_i N_i^{-3})$. The train and the exponential differ by a small, nonzero image term. This proof supplies neither a usable numerical value of $C_\ell$ nor a lower bound on the radius of the comparison neighborhood. The measured differences at a given cutoff require their own checks.

## Assumptions and background

Use the same post-emission dust law, fixed exterior mass, carrier equations, marker data and stationary initial oscillators in both problems. In particular both the background and tangent oscillator data are quiet. Compare the stated finite spectra, or continuous causal kernels obeying the following conditions on the interval in use.

* The kernels are uniformly bounded, for instance by 101 for the finite spectra. The reference is Lipschitz on the lag interval. The nearby kernels need **no common derivative bound**.
* The integrated equations use the work rule of [the oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md) and the [linear kernel identity](KERNEL.md). For an infinite train use this convolution description. Its work on each prefix is nonnegative by the uniformly converging positive-weight series and the finite oscillator energy identity on that drive.
* The reference has positive material energy and the compact bounds of the [first turn](../../checkpoint_2026_12_13/bath/TURN.md) and [causal region](../return_wave/GEOMETRY.md). In particular the turn is simple, the relevant clocks have positive bounded rates, and conformal time to the turn is strictly below 4.2. The train obeys the same pre-turn kernel estimates by dropping the finite-tail terms. These bounds and the strictly positive initial material stores give a positive minimum of the material density through the turn. The density label is nondecreasing and positive by activation. Before then the primary store remains nonzero.
* The reference crosses the nonsmooth coefficient joins transversely, with no other contacts on the traversed branches. Here $g$ changes slope at the crest and shoulder exit, crossed with $u>0$. The potential has continuous first derivative and bounded piecewise Lipschitz second derivative, and the guarded transfer profile has Lipschitz first derivatives on the relevant compact set. Use the passive branch until the density trigger, identical for all kernels. At joins the background vector field is continuous, so the first variations match continuously. A crossing with a discontinuous velocity law would require separate matching.

Use background conformal time $\eta$ as the independent variable for each homogeneous solution, including clock readings among its variables. All local right-hand sides are Lipschitz on a compact neighborhood, including the work rate $fZ$. There $f=cgu$ is Lipschitz in the state. The reference drive starts at zero and its derivative has bounded variation. Indeed the bounded equations give Lipschitz states, $K_* *f_*$ is Lipschitz, and $f_*'$ is piecewise Lipschitz with finite jumps at the shoulder joins. Continue the reference just past its turn, inside lag 4.2.

For the two background vectors $B,B_*$, the first bound in (2) of [the kernel calculation](KERNEL.md) gives
$$
 |Z-Z_*|(\eta)\le C\epsilon+
 C\int_0^\eta|B-B_*|(x)\,dx .
$$
The integral comes from $K*(f-f_*)$. Integrating the background equations and applying Grönwall gives $O(\epsilon)$ in the state and then in its conformal derivative. Local continuation on the compact neighborhood follows by this same first-exit estimate for small $\epsilon$. The simple first zero of $H$ and transverse crossings therefore move by $O(\epsilon)$, since outside their small neighborhoods the reference stays away from the event values. The proper times move by the same order.

Normalize the two intervals separately by $z=\eta/\eta_b$, where $\eta_b$ is that solution's conformal time at the turn. Comparing at equal $z$ still gives $O(\epsilon)$ differences in background states, their first derivatives and $Z$. The value of $f'$, and coefficients involving $g_\phi$ or $V''$, differ by $O(\epsilon)$ except on intervals of total length $O(\epsilon)$ between corresponding joins, where they remain bounded. Thus their integrated absolute differences are $O(\epsilon)$.

## Keeping the perturbed clock without losing the bound

Include the clock tangent $\zeta$ among the linear surface states $X$. Keep $\delta E$ to check work if desired. Eliminate the internal pairs by (1) of the kernel calculation. In the [shifted wall equations](../scalar/MASTER.md) the tangent force sum $\delta Z$ occurs only on the right-hand side of the scalar velocity equation and the optional energy equation. Its multipliers before integration in $z$ are $-\eta_b g/c^3$ and $\eta_b f$, respectively. No instantaneous outgoing wave or listed turn observable uses $\delta Z$ directly. In particular the acceleration uses the background force, pressure perturbation and velocity rather than a perturbation of the material force.

Let $M(z)$ denote the running maximum of differences of linear surface states and wave traces and derivatives as specified below. In the integrated equations the contribution of the memory difference on $[0,z]$ is bounded by
$$
 C\epsilon+C\int_0^z M(r)\,dr .                                      \tag{1}
$$
To verify this, use the two sources $h=v-\zeta f'$ and $h=f'$ in the exact tangent formula. Each reference source is of bounded variation since the reference surface states are Lipschitz and the coefficients piecewise Lipschitz. The factors outside the convolutions, including $\zeta$, are bounded and Lipschitz for the reference. The normalized convolution is
$$
 (\mathcal K h)(z)=\eta_b\int_0^z K(\eta_b(z-r))h(r)\,dr .
$$

1. In replacing the states and coefficients in sources and outside factors by reference ones, keep the nearby kernel. The integrated source differences are bounded by the right side of (1), using the preceding join estimate and the fact that the lapse is a bounded linear function of the state and the incident wave. The same bound applies to the integrated changes of multipliers. The undifferentiated kernels are uniformly bounded.
2. At fixed $\eta_b$ and with the reference sources and factors, replace $K$ by $K_*$. The second primitive of the normalized kernel difference is $D_2(\eta_b z)/\eta_b$ with $D_2$ as in the kernel calculation. Estimate (2) there bounds the integrated defect by $C\epsilon$, including jumps. Taking absolute values of the instantaneous defect before integration would lose this argument.
3. Change $\eta_b$ to $\eta_{b,*}$ only in the reference kernel. Its Lipschitz bound and the turn-time estimate cost $O(\epsilon)$. No derivative of a rapidly oscillating finite kernel occurs in this step.

All comparisons use the same normalized coordinates. A bounded interval for $\eta_b$ away from zero follows from the reference bounds. Linear surface variables can be bounded provisionally by a fixed number above the reference maximum. The estimate below closes this continuation assumption.

## Comparing both vacuum regions

The moving surfaces require care because an arrival time samples a wave at a kernel-dependent label. Use [outgoing rows](../return_wave/NUMERICS.md) with label $z$, matching the same exterior retarded coordinate $U_o(z)=U_w(z)$ at the receiver and the dust. In the interior take $U_i(z)$ at that dust event. Use advanced columns $V_o(r)=V_w(r)$ and $V_i(r)$ at the dust, with $0\le r\le z$. The exterior donor position on the row has label
$$
 p(z)=V_o^{-1}\left(\max\{V_o(0),V_{o,d}(z)\}\right)\le z .
$$
The null coordinates and their first derivatives change by $O(\epsilon)$ because the dust and wall clock maps stay regular. The cut $p$ is Lipschitz, increasing once positive, and changes by $O(\epsilon)$. Before it becomes positive the exterior interval from the donor to $V_o(0)$ is quiet. On this interval the donor has received no signal, and its perturbed states and the entering wave vanish.

For each vacuum region $j=o,i$ set $P_j=\partial_{V_j}\Phi_j$, $Q_j=\partial_{U_j}\Phi_j$ and $W_j=\mathcal V_j/4$ for its master potential. In this section primes on null coordinates denote label derivatives. Write $Y_j^d$ for the master **field** trace $2y_j/\sqrt R$ on the donor. Use $p_o=p$, $p_i(z)=z$. Then
$$
\begin{aligned}
 \Phi_j(z,r)&=Y_j^d(z)+\int_{p_j(z)}^r P_j(z,v)V_j'(v)\,dv ,\\
 P_j(z,r)&=P_j(r,r)-\int_r^z U_j'(a) W_j(a,r)\Phi_j(a,r)\,da ,\\
 Q_{i,d}(z)&=-\int_0^z W_i(z,r)\Phi_i(z,r)V_i'(r)\,dr ,\\
 Q_w(z)&=Q_{o,d}(z)-\int_{p(z)}^z W_o(z,r)\Phi_o(z,r)V_o'(r)\,dr .
\end{aligned}                                                       \tag{2}
$$
One may use the first two equations as a mathematical extension for $r<p(z)$ in the exterior triangle. No continued value there affects the physical region since $p$ is nondecreasing. The extended integral equations have bounded coefficients on this compact triangle. The exterior inverse tortoise coordinate stays above the horizon for finite depth, and no interior ray used here reaches the center. The potentials and clock factors in (2) change uniformly by $O(\epsilon)$. The second line with known physical data extends the remaining columns by an ordinary Volterra iteration in $z$, using the first line. This extension has no physical interpretation inside the dust.

For each solution bounded states imply Lipschitz master traces in time. For the reference, $P_j$ has a bounded $z$ derivative along each fixed column by (2), and $\Phi_j$ is Lipschitz in both arguments from the first equation and moving limits. Hence the two integrals defining the incident $Q$ values are Lipschitz in $z$. The [dust output](../return_wave/DONOR.md) $Q_{o,d}$ uses the interior $Q_{i,d}$ and donor state, with **no direct exterior** $P_o$ term. Thus $Q_w$ and the [wall output](../scalar/MASTER.md) $P_o(z,z)$ are Lipschitz. The second line of (2) now gives Lipschitz dependence of $P_o$ on $r$, so $P_o(z,p(z))$ is Lipschitz too. This gives the same regularity for $P_i(z,z)$ and $P_i$. These regularity statements start from the bounded continuous solution. Existence for finite systems follows from the [slab argument](../return_wave/ESTIMATE.md). With the train, use (1) of the kernel calculation in that iteration. A bounded convolution on a new slab adds a bounded past term and a current integral of length proportional to the slab width. Integrated surface rates retain the same small-width contraction. Only the first master derivatives are needed.

## Closing the estimate

Use $M(z)$ for the supremum up to row $z$ of differences of $X$, both $P$ fields on the common triangle, $\Phi_j$, $Q_{i,d},Q_{o,d},Q_w$ and the exterior $P$ input at the cut. Define $E(z)=\epsilon+\int_0^z M(r)\,dr$. All differences below are taken at common labels, except when explicitly evaluating at the cut.

* The integrated surface equations with (1), their common initial states, and the $O(\epsilon)$ integrated coefficient differences give $|\Delta X(z)|\le C E(z)$.
* The second line of (2) gives $|\Delta P_j(z,r)|\le|\Delta P_j(r,r)|+C E(z)$. Integrating in $r$ from zero to $z$ costs at most $C E(z)$ since the diagonal differences at $r$ are included in $M(r)$. Hence the first line bounds $|\Delta\Phi_j(z,r)|$ by $C E(z)$, including the change of the lower limit.
* The last two lines now bound $|\Delta Q_{i,d}|$ and $|\Delta Q_w|$ by $C E(z)$, using again that the exterior dust output uses only the interior input and the donor state. The algebraic wall output then bounds the exterior diagonal difference $|\Delta P_o(z,z)|$ by $C E(z)$ and thus the entire exterior $P_o$ difference by the second line.
* At the moving cut use that exterior estimate plus the reference Lipschitz constant times $|\Delta p|$. This gives $C E(z)$ for the exterior input at the dust. The transmitted interior diagonal derivative and hence the entire interior $P_i$ field obey the same bound.

It follows that $M(z)\le C E(z)$. Grönwall closes the small-difference continuation and gives $M(1)\le C_\ell\epsilon$. Evaluate the four outputs using the event corrections in the [pulse calculation](../pulse/TRANSFER.md). The factors $1/\dot H_b$ and $1/R_{\rm material}$ are bounded at the reference and for sufficiently small discrepancies. These output maps are Lipschitz in the controlled quantities there. This proves the claim. In the vacuum control the dust cut can simply be omitted, with the quiet lower advanced edge and the exterior potential continued throughout.

The argument concerns the first variation in marker contrast for a fixed harmonic, over a finite causal region. It does not estimate nonlinear remainders, arbitrary incoming waves, angle-uniform stability or convergence of numerical time grids. A direct value of the tangent force sum at a nonsmooth join is outside the claimed output list.
