# What does the timing information cost?

This is a cost for the [specified internal oscillators](ACTION.md) with fixed coupling, lapse and period. It does not measure radiated gravitational energy. Work per unit reference volume in the static frame at a point of the active region $\eta=1$. The frame is independent of time.

## Exact norm and finite versions

Continue the compact tension, pressure, energy and flux components together by $S(T+L)=-S(T)$. Use vectors of fifteen Frobenius components and expand in positive odd harmonics with $\nu_n=n\pi/L$,
$$
 S(T)=\sum_n [a_n\cos\nu_nT+b_n\sin\nu_nT].
$$
This basis is complete on a cell of length $L$ by odd-frequency extension to a circle of length $2L$. A shift of time origin only rotates each coefficient pair. For the readout $g_c/n$ the required oscillator at that frequency is exactly $n/g_c$ times the corresponding term. Orthogonality fixes the initial data for each such oscillator uniquely if a whole cell is prescribed. Excluding the spare, their total energy is
$$
 \boxed{E_s=\frac{\pi^2}{2g_c^2L^2N^2}
 \sum_n n^4(\|a_n\|^2+\|b_n\|^2)
 =\frac{L}{\pi^2g_c^2N^2}\int_{\rm cell}\|\partial_T^2 S\|_{\rm F}^2\,dT .}
$$
The first equality uses proper time, the second Parseval. Finite energy here is equivalent to $H^2$ with both value and first derivative matched with opposite sign. Smooth compact support suffices. The freedom to encode arbitrarily many timing details is paid for by the fourth power of the mode number. A finite sum cannot vanish on an open interval and then switch on, by analyticity.

With only the first $J$ frequencies, orthogonal projection minimizes the integrated squared component error. That error equals $L/2$ times the sum of the omitted squared coefficient norms. Crucially, the same projection applied at **every radius and to all components** preserves conservation. The background connection and frame are static. Integration by parts has cancelling endpoint terms for a time derivative, and spatial derivatives commute with the projection because the coordinate frequencies and cell are common. The support in space does not enlarge. Projected data therefore give a solution of the finite matter equations, including the label equations, after padding. Allow slack for the supremum of the projected stress, uniformly bounded by absolute convergence. This is a solution with precursors. It need not permit the original quiet gravitational initial conditions. Propagation of those errors through both moving interfaces remains to be calculated.

When only a shorter interval is specified, any continuation through the remaining gap of length $d$ must join its terminal value and slope $(y_0,v_0)$ to the negatives of its initial ones $(y_1,v_1)$. A sharp componentwise lower bound on the missing integral is
$$
 \frac{12}{d^3}\left\|y_1-y_0-\frac d2(v_0+v_1)\right\|^2+
 \frac1d\|v_1-v_0\|^2.
$$
The cubic Hermite interpolant attains this among $H^2$ functions since its second derivative is orthogonal to the second derivative of every perturbation with clamped endpoints. This lower bound need not be achievable under spacetime conservation. For quiet endpoints the zero continuation works even with conservation.

## A sharp short-time law

Keep the vacuum field $h$ fixed in the chosen reconstruction gauge. Use $q(T)=Q((T+b)/b)$ on $[-b,0]$ going from zero to one and constant outside. The [full stress](PRESSURE.md) is
$$
 S=A(T)q''+B(T)q'
$$
in vector notation, with smooth fixed coefficients. At any point with $\|A(0)\|>0$ and fixed $L,g_c$, the infimum over smooth switches that are constant near both ends satisfies
$$
 \boxed{\inf_Q E_s=
 \frac{L}{\pi^2 g_c^2N^2 b^7}
 \left[100800\,\|A(0)\|^2+O(b)\right].}
$$

Indeed with $s=(T+b)/b$,
$$
 b^4 S''=A Q^{(4)}+b(2A'+B)Q^{(3)}
 +b^2(A''+2B')Q''+b^3 B''Q'.
$$
On the right primes of the coefficients are time derivatives and derivatives of $Q$ are in $s$. The difference from $A(0)Q^{(4)}$ has $L^2(ds)$ norm at most $C b\|Q^{(4)}\|_2$, by integration from the flat endpoint and bounded coefficient derivatives. This estimate is uniform even if the switch changes with $b$. Squaring and using $dT=b\,ds$ gives the power seven. The same proof in a spatially weighted squared norm holds on fixed compact regions if $A(0)$ has nonzero norm there.

Among switches with vanishing first three derivatives at both ends the minimizing polynomial for $\int_0^1|Q^{(4)}|^2 ds$ is
$$
 Q_*(s)=35s^4-84s^5+70s^6-20s^7.
$$
Integrating by parts four times makes the cross term with any admissible variation zero since the eighth derivative vanishes. Direct integration gives $100800$. Extending by constants, compressing into a slightly shorter interval and mollifying within the remaining margins gives smooth monotone competitors approaching the same infimum in $H^4$. Equality for the polynomial does not make its constant extension smooth.

For nonzero compact master displacement the [earlier pressure argument](../../checkpoint_2026_12_15/incident/SWITCH.md) gives a radial interval and angular patch with nonzero $A(0)$. With $E_s\le E_*/2$, $\eta=1$, the spherical profile must obey $\rho\ge16f\sup_\Omega E_s$. Integrating over a fixed interval gives an order $b^{-7}$ lower mass cost in this family. A fixed smooth switch and a fixed profile scaled by a sufficiently large constant times $b^{-7}$ suffice, since the stress supremum grows at most as $b^{-2}$. The latter power alone would have sufficed for supporting a prescribed signed stress without the clock budget. The orders of magnitude are for coefficients per unit perturbation. At fixed physical amplitude the linear expansion cannot be trusted down to arbitrarily small $b$.

Different readouts, increasing gain, changing $L$ with $b$, choosing a different gauge before switching, or changing the underlying matter can change the cost. Doubling speed at fixed parameters approaches a factor $2^7=128$ in this particular limit. [Sharp spherical mass coefficient](BUDGET.md) · [Exact checks](check_cost.py) · [A finite-duration example](NUMERICS.md)
