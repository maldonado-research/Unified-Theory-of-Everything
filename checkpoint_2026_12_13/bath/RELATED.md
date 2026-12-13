# Can a mixture of relaxation times reproduce the HDblast echo?

The [HDblast finite channel study](https://doi.org/10.5281/zenodo.25163479) replaced an assumed heat sink with a quiet, reflecting internal line. Its energy gravitates and can return to the scalar. The line and a continuum of oscillators can have exactly the same homogeneous pressure law. That does not make their response histories interchangeable.

**Fixed-history test.** Take any of the 32 short-channel rows in that study. Drive a quiet positive mixture of exponential filters with the same scalar velocity. Allow its overall impedance to differ by up to 0.02%. If its early work matches within $2\times10^{-7}$, its later force impulse must differ by more than **0.00217**. All quantities here use HDblast units. The result concerns matching an existing history. It does not rule out a turn on a different trajectory.

## Where the models agree

Use the [HDblast action and compliant contact][channel] with radius ratio $\alpha$, conformal time $ds=dt/\alpha$ and input displacement $G(\phi)$. Put $v=dG/ds$. The force on the contact in conformal units is $P$. If the contact stiffness is $k$ and the impedance is $z$, before a return
$$
P_s=\Lambda(zv-P),\qquad \Lambda=k/z,\qquad E_s=vP .
$$
The driving scalar feels $-G_\phi P/\alpha^4$. The line plus contact has density $E/\alpha^4$ and pressure one third of this density under the stipulated metric dependence. With no return this is precisely the retarded Drude response. For an initially quiet system
$$
E(s)=P(s)^2/(2k)+\int_0^s P(r)^2/z\,dr.
$$
The first term is the energy in the compliant contact. The second is energy carried away along the line. Assigning the same work to an extra radiation fluid would count it twice. This construction alone supplies no mechanism for equilibration.

The following comparison uses the **ideal** HDblast reflecting contact, $G(\phi)=\phi$, and a channel round trip of 2. It does not prescribe the nonlinear $G$ of the shell calculation in this edition.

## Early work constrains later impulse

For each rate $\lambda>0$, let $p_\lambda(0)=0$ and $p_\lambda'=\lambda(v-p_\lambda)$. Consider a probability measure $\nu$ on rates and $P_D=\tilde z\int p_\lambda\,d\nu$. Rates and weights are fixed throughout. For an early window $[0,T]$ write $N=\int_0^T v^2\,ds>0$, $W=\int_0^T vP_D\,ds$. At a single rate, abbreviate $p=p_\lambda$ and set $d=v-p$. Then
$$
D_\lambda=N-\int_0^T vp\,ds=\int_0^T d^2\,ds+\frac{p(T)^2}{2\lambda},\qquad
N\le (2+\lambda^2T^2/2)D_\lambda .
$$
Indeed $p(s)=\lambda\int_0^s d(r)\,dr$ gives $\int p^2\le(\lambda T)^2\int d^2/2$ by Cauchy–Schwarz. Expanding $(d+p)^2$ and integrating the cross term gives the inequality.

Suppose $|v|\le V$ through a later interval $I$ of duration $B$. Each filtered velocity satisfies $|p|\le V$. Integrating $p-v$ directly or using the equation for $p'$ yields
$$
\left|\int_I(p-v)\,ds\right|\le 2V\min(B,1/\lambda).
$$
Since $\min(B,1/\lambda)^2(2+\lambda^2T^2/2)\le2B^2+T^2/2$, averaging and applying Cauchy–Schwarz over rates gives
$$
\boxed{\left|\int_I(P_D-\tilde z v)\,ds\right|^2
\le 4V^2\tilde z^2(2B^2+T^2/2)
\frac{\tilde z N-W}{\tilde z N}.}
$$
This needs no bound on the number of relaxation times, no monotonicity of the scalar, and no differentiation of the input.

## Applying the published intervals

Use $T=B=1/4$, $I=[2,2.25]$ and $V=0.2$. By the [force bounds][bounds], through this interval $\alpha\le1$, $v=\alpha u$ and the conformal force error is bounded by $\delta=10^{-6}$. The [event][events] and [sample][samples] tables give $0.99\le z\le1.01$, $0.000166\le E(T)\le0.000187$ and $\phi(T)\ge0.004463$. The early force is $zv$ to within $\delta$, so $|E(T)-zN|\le\delta VT$. On the return interval the [echo sign][signature] gives
$$
\left|\int_I(P_{\rm line}-zv)\,ds\right|\ge2z\phi(T)-B\delta>0.008836 .
$$
This concerns the internal force alone. Recovering it from scalar motion would also require separating the external and wave forces.

Set $\epsilon=0.0002$ and assume $|\tilde z/z-1|\le\epsilon$ and $|W-E(T)|\le 2\times10^{-7}$. Then
$$
\tilde z N-W\le \epsilon(0.000187+\delta VT)+\delta VT+2\times10^{-7},\qquad
\tilde z N\ge (1-\epsilon)(0.000166-\delta VT).
$$
The boxed inequality, plus $\epsilon z VB$ for the impedance shift, gives $|\int_I(P_D-zv)\,ds|<0.00666$. Subtraction proves the stated separation. The [rational check](check_echo.py) uses the [published table extract and source hashes](RELATED.json). It assumes the external enclosures and does not repeat the HDblast simulations.

## An independent test with imposed pulses

For two identical nonzero, nonnegative velocity pulses of duration $d$ beginning $D>d$ apart, the energy ratio after the second to after the first obeys
$$
2+2e^{-\lambda D}\le E_2/E_1\le 2+(1+e^{-\lambda d})e^{-\lambda(D-d)}
$$
for a single exponential response. To see this, let $f$ be the first pulse, $K(r,s)=e^{-\lambda|r-s|}$, $A=\int f(s)K(0,s)\,ds$, $C=\int f(s)K(d,s)\,ds$ and $L=\iint f(r)K(r,s)f(s)\,dr\,ds$. Direct integration gives $E_1=\tilde z\lambda L/2$ and $E_2/E_1=2+2e^{-\lambda(D-d)}AC/L$. Symmetrizing the product in $AC$ replaces the kernel by $e^{-\lambda d}\cosh(\lambda(r-s))$, giving $AC\ge e^{-\lambda d}L$. For the upper bound, $K$ is positive semidefinite by its nonnegative Fourier transform. Cauchy–Schwarz in the kernel form against unit point masses at the two endpoints gives $4AC\le(A+C)^2\le2(1+e^{-\lambda d})L$. Concentrating a pulse near one point approaches the lower bound. Equal narrow packets at both endpoints approach the upper bound.

Positive mixtures with finite nonzero first-pulse energy average these ratios with first-energy weights. Their ratio lies strictly between 2 and 4. The [ideal HDblast echo test][signature] instead gives 0 or 4 at the exact round trip. Those two extremes rely on the channel spectrum and termination. These are controlled inputs, not cosmological measurements.

The [public HDblast page](https://maldonado-research.github.io/HDblast/) matched the [archived source][site] at retrieval. The other four public repository heads listed in the [metadata](RELATED.json) were unchanged since the [previous comparison](../response/RELATED.md).

[channel]: https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_FINITE_CHANNEL_20261213/channel.md
[bounds]: https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_FINITE_CHANNEL_20261213/enclosures.md
[events]: https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_FINITE_CHANNEL_20261213/events.csv
[samples]: https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_FINITE_CHANNEL_20261213/snapshots.csv
[signature]: https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/research/HDBLAST_FINITE_CHANNEL_20261213/signature.md
[site]: https://github.com/maldonado-research/HDblast/blob/4007a7371ce9f761177281ea1f18c2a2ce7cbb3c/site/index.html
