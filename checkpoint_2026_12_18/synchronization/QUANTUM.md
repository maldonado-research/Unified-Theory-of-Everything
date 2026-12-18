# Reading one quantum clock to time a stress pulse

A source that knows its firing phase in advance needs no new timing measurement. Consider instead a uniformly unknown phase over one full period, carried by a finite quantum system. How accurately can a classical controller read that reference and reproduce the [prepared stress](../emitter/COST.md)?

The answer depends on the entire spectrum. For the projected degree-20 example below, 512 adjacent energy levels give a best relative root mean square error of **49.66%** with one time and one gain. More than 31,800 levels are necessary for 1% even if the controller can change the waveform. The [switch calculation](#tradeoff-between-timing-and-oscillator-energy) gives a second result. Approaching the most timing-tolerant short switch forces the classical oscillator energy coefficient to diverge, with a sharp leading constant.

These are idealized source calculations. There is no conversion here from stress error to expansion error. The [earlier inverse theorem](../emitter/TIMING.md) concerns one-sided delays over a finite observation, whereas the prior below allows both early and late firing.

## Operational assumptions

* Write $\theta=\pi T_0/L\bmod 2\pi$ for a translation of the target. The receiver of the clock has a perfect local time standard and no other information about $T_0$. A ready clock arrives before preparation. The arrival event carries no phase information.
* The entire encoding is $\rho_\theta=U_\theta\rho U_\theta^\dagger$, $U_\theta=\sum_{j=0}^{D-1}e^{-ij\theta}\Pi_j$, with orthogonal energy projections resolving the identity. This includes mixed input, degeneracies and an unchanged ancillary system. At static lapse $N$, a ladder evolving in proper time would span $(D-1)\hbar\pi/(LN)$ in energy. This is a spectral span. No bound on mean energy alone is assumed.
* Allow any measurement with classical outcome $y$, then choose a launch phase $\hat\theta$ and real amplitude multiplier $a$, each depending on $y$. The loss is the squared component norm of the difference integrated over the full period divided by the target's integrated squared norm. The same time and gain can be applied across the source. The norm can be local or spatially integrated with fixed positive weights.
* No direct coherent transfer from the clock to the target is modeled. Several probes would have to be counted through their total encoding generator. A prior shared schedule, an independent timing signal, or extra phase-bearing copies change the problem. A measurement on one half of an entangled pair without a communicated result cannot update the other party's timing distribution. Tracing out the measured system after any trace-preserving operation on it leaves the other reduced density matrix unchanged.

## Exact optimum, including conditioning on success

Let $p_n$ be the fraction of total power in the positive harmonic $n$ and its conjugate, counting all components. Only odd harmonics occur and $p_0=0$. Normalize $\sum p_n=1$. Orthogonality gives the loss
$$
 1+a^2-2a C(\theta-\hat\theta),\qquad
 C(x)=\sum_{n>0}p_n\cos(nx).
$$
Define the real symmetric matrix $K_{jk}=p_{|j-k|}/2$ for $0\le j,k<D$ and put $\lambda=\lambda_{\max}(K)$. The optimum mean losses are
$$
 \boxed{R_{\rm fixed}^2=2(1-\lambda)\quad(a=1),\qquad
 R_{\rm gain}^2=1-\lambda^2\quad(a\ \text{free}).}
$$

For a measurement effect or effect density $M_y$, the likelihood is the squared Hilbert-Schmidt norm of
$\sum_j e^{-ij\theta} M_y^{1/2}\Pi_j\rho^{1/2}$.
After including $\hat\theta$ in the coefficients and normalizing the likelihood, the posterior relative to uniform phase is thus a sum of squared moduli of degree $D-1$ polynomials with total squared coefficient norm one. Integrating $C$ against it gives a sum of quadratic forms of $K$. Its magnitude is at most $\lambda$ by replacing every coefficient by its modulus and using entrywise nonnegativity of $K$. Minimization over $a$ gives the stated lower bounds **for each outcome**. Selecting a nonzero fraction of trials on the basis of outcomes cannot improve these bounds.

For equality prepare a real unit top eigenvector of $K$ over one state per level. Measure with effects $|e_x\rangle\langle e_x|\,dx/(2\pi)$, $|e_x\rangle=\sum_j e^{-ijx}|j\rangle$ on the occupied ladder. Fourier orthogonality gives completeness. At every outcome take $\hat\theta=x$ and, when adjustable, $a=\lambda$. This applies standard quantum clock optimization to a waveform cost. See [Bužek, Derka and Massar, Eqs. (5)–(8)](https://arxiv.org/pdf/quant-ph/9808042).

## Can one guarantee a small positive delay?

For a chosen residual interval of coordinate width $d$ modulo $2L$, let $w=d/(2L)\in(0,1)$. The same polynomial proof with an interval indicator gives a sharp maximum success probability
$$
 P_{\rm win}=\lambda_{\max}\!\left[w\,\mathrm{sinc}\big(\pi w(j-k)\big)\right]_{j,k=0}^{D-1}
 \le Dw,\qquad \mathrm{sinc}(x)=\sin(x)/x .
$$
Center the interval by shifting the estimate. A top eigenvector and the same measurement attain the bound. The trace gives the inequality. Strictly $P_{\rm win}<1$, since a nonzero trigonometric polynomial cannot vanish on an open arc. This holds even after selecting outcomes. At $D=512$, $L=32b$, the best probability of a residual in $[0,b/100]$ is **0.07985986**. This is a separate optimization from the stress loss. The concentration matrix is the familiar discrete prolate matrix. See the related phase estimation application by [Patel et al., Eq. (30) and Appendix D](https://arxiv.org/pdf/2403.18927).

## Bounds that survive redesigning the waveform

Let $R_{\rm any}$ allow any classical waveform depending on $y$. For each harmonic define
$$
 u_n=\cos\!\frac{\pi}{1+\lceil D/n\rceil}.
$$
The absolute conditional mean of $e^{in\theta}$ is at most $u_n$. Rotate the estimated phase to make this moment real and apply the quadratic form argument to a single cosine. Its matrix splits into chains with stride $n$ and longest length $\lceil D/n\rceil$. A chain of length $m$ with edge weights $1/2$ has top eigenvalue $\cos(\pi/(m+1))$ by the sine recurrence. All moments with $n\ge D$ vanish.

The mean-square optimal unrestricted output is the posterior mean waveform. Its energy fraction is the weighted sum of the squared moduli of those moments. Conversely the trial state $v_j=\sqrt{2/(D+1)}\sin((j+1)\alpha)$, $\alpha=\pi/(D+1)$, yields moments
$$
 t_n=\sum_j v_jv_{j+n}=
 \frac{(D-n)\cos(n\alpha)+\sin((n+1)\alpha)/\sin\alpha}{D+1}
 \quad(n<D)
$$
and zero otherwise, extending $v$ by zero. Thus
$$
 \sum_n p_n(1-u_n^2)\le R_{\rm any}^2\le R_{\rm gain}^2
 \le 1-\left(\sum_n p_n t_n\right)^2 .
$$
The same lower bound applies if a real emitter can implement only a subset of these outputs.

For $M_j=\sum_n n^j p_n$, the fixed-gain loss is at most $2(1-\cos\alpha)M_2$. Indeed the norm of an $n$-step difference of $v$ is at most $n$ times the one-step difference norm. Since $D^2(1-u_n^2)\to\pi^2 n^2$ for fixed $n$, summing the lower bound first over finite subsets proves for all three optima, when $M_2<\infty$,
$$
 \lim_{D\to\infty}D R=\pi\sqrt{M_2}
 =L\,\frac{\|\partial_T S\|_2}{\|S\|_2}.
$$

## The degree-20 example

Use the first 256 odd tones from [the stress calculation](../emitter/check_clocks.py) at $r\simeq4.68655$, with 800 receiver intervals, $b=0.000024$ and $L=32b$. The omitted relative RMS is about $3.86\times10^{-5}$. All numbers below concern the retained target alone.

| Levels $D$ | Optimal correlation $\lambda$ | Relative RMS with gain |
|---:|---:|---:|
| 32 | 0.012288 | 0.999925 |
| 64 | 0.072881 | 0.997341 |
| 128 | 0.305525 | 0.952184 |
| 256 | 0.644051 | 0.764982 |
| 512 | 0.868000 | 0.496565 |

The large-$D$ coefficient is 320.4954. At 31,800 levels the unrestricted lower bound on RMS is 0.0100214. At 32,768 levels the sine trial with one gain gives 0.0097680. Both estimates use finite sums. Doubling the switch grid from 256 to 512 steps changes the table's RMS entries by less than $10^{-8}$. These are numerical checks on a sampled example.

## Tradeoff between timing and oscillator energy

Use the full pulse $S=A(T)q''+B(T)q'$ of [Edition 42](../emitter/COST.md), $q=Q((T+b)/b)$ and $\|A(0)\|>0$. Fix a real $H^4$ switch from 0 to 1 with its first three derivatives zero at both ends. As $b$ and the requested relative RMS $\epsilon$ both go to zero at fixed $L$, the minimum ladder length for any of the three tasks obeys
$$
 D_{\min}\sim\frac{L}{b\epsilon}c_Q,\qquad
 c_Q=\frac{\|Q'''\|_2}{\|Q''\|_2}.
$$
Indeed rescaling the integrals gives $\pi\sqrt{M_2}\sim (L/b)c_Q$ and $M_4=O((L/b)^4)$. The spectral weight on $n^2\ge M_2/2$ is at least $M_2^2/(4M_4)$ by Cauchy-Schwarz. The lower bound above therefore forces $Db/L\to\infty$ for vanishing loss. In that regime the lower sum is $\pi^2 M_2/D^2+O(M_3/D^3)$, using $1-u_n^2=\pi^2(n/D)^2+O((n/D)^3)$ uniformly, and $M_3\le\sqrt{M_2M_4}$. The upper bound has the same leading term. The fixed-switch qualification matters when comparing different shapes.

Set $\kappa=2\pi$, $\delta=c_Q^2/\kappa^2-1$, and $J=\int_0^1|Q^{(4)}|^2ds$, the shape coefficient multiplying the classical $b^{-7}$ law. Then
$$
 \boxed{\delta>0,\qquad \liminf_{\delta\to0}\delta J\ \ge\ 32\pi^4 .}
$$
The constant is sharp even for monotone switches. The energy-optimal septic has $J=100800$, $c_Q=\sqrt{44}$, just 5.57% above the infimum $2\pi$. For the beta $(9,9)$ switch the corresponding $c_Q$ is $\sqrt{1302/13}$.

**Lower bound.** Expand $Q''=\sum_{n\ge1}(a_n\cos n\kappa s+b_n\sin n\kappa s)$ using its zero mean and periodic value and slope. Put $m_n=a_n^2+b_n^2$, $M=\sum m_n$, $E=\sum n^4m_n=2J/\kappa^4$. Then $\delta M=\sum(n^2-1)m_n$. Equality at zero would require a single harmonic whose value and slope both vanish at the endpoint. This would make the switch trivial.

As $\delta\to0$, $\sum_{n\ge2}(|a_n|+|b_n|)=O(\sqrt{\delta M})$ by Cauchy-Schwarz. Since $\sum a_n=0$, $b_1^2/M\to1$. The unit step requires $\sum b_n/n=\kappa$ by integrating $(1-s)Q''$. Thus $M\to\kappa^2$ and $b_1\to\kappa$. The endpoint slope condition requires $\sum n b_n=0$. For $h>0$,
$$
 b_1^2\le(\delta M+h^2E)
 \sum_{n\ge2}\frac{n^2}{n^2-1+h^2 n^4}.
$$
The sum is $\pi/(2h)+O(1)$ since subtracting $1/(1+h^2n^2)$ leaves a difference bounded by $1/(n^2-1)$ termwise. Choose $h=\sqrt{\delta M/E}\to0$. This gives $b_1^2\le(\pi+o(1))\sqrt{\delta M E}$, hence the claimed bound.

**Attainment in the limit.** For integer $m\to\infty$ take $w_n=1/(1+(n/m)^2)$ for $2\le n\le m^2$, $R=\sum w_n$, $d_0=1/(R-\sum w_n/n^2)$ and
$$
 Q'_m(s)=d_0\sum_n w_n\left[(1-\cos\kappa s)
 -\frac{1-\cos n\kappa s}{n^2}\right].
$$
Each summand is nonnegative by $|\sin(nx)|\le n|\sin x|$. The integral is one, and all three required endpoint derivatives vanish. Direct integration gives
$$
 \delta_m=\frac{\sum(1-n^{-2})w_n^2}{R^2+\sum w_n^2/n^2},
 \qquad J_m=\frac{\kappa^6d_0^2}{2}\left(R^2+\sum n^2 w_n^2\right).
$$
Riemann sums give $R\sim m\pi/2$, $\sum w_n^2\sim m\pi/4$ and $\sum n^2 w_n^2\sim m^3\pi/4$. Thus $\delta_m\sim1/(\pi m)$, $J_m\sim\kappa^6 m/(2\pi)$ and $\delta_m J_m\to32\pi^4$. Smooth switches constant near both endpoints approach the same product by compressing and mollifying each constant extension in $H^4$ to sufficient accuracy before increasing $m$.

This comparison concerns two shape coefficients. It does not add a quantum energy span to a classical energy density or assume that the short-switch asymptotic holds uniformly along a varying sequence of shapes.

[Reproduce the probability, waveform and shape checks](check_quantum.py)
