# How much does an error in the final record matter?

**The exact endpoint test is extremely sensitive to independent errors in the oscillator record.** This follows from the size of that specific test outside the interval of physical history. The calculation below bounds the error of one way of using the data. It places no lower bound on the accuracy required by every possible method.

Use the first $N=16384$ positive frequencies of one group, $5.994\le T\le6.006$, $p=\pi/T$, $\Omega_j=(2j+1)p$ and $|\widetilde\Omega_j-\Omega_j|\le10^{-8}$. Denote the signed set of shifted frequencies by $\mathcal F$. The moments of the real drive difference $h$ are
$$
m_\omega=\int_0^{5.5} h(x)e^{i\omega x}\,dx,\qquad m_{-\omega}=\overline{m_\omega}.
$$
As in the [history calculation](REACH.md), the moments here are **after dividing** by each nonzero coupling. Small couplings make that division important.

## Error in the specific endpoint test

Write the shifted test from the history calculation as $\widetilde P(x)=\sum_{\omega\in\mathcal F}b_\omega e^{i\omega x}$. With errors bounded in modulus by $\delta$ in each positive-frequency moment, the largest possible absolute error in the scalar test is
$$
\delta\sum_{\omega\in\mathcal F}|b_\omega|.
$$
Indeed $b_{-\omega}=\overline{b_\omega}$ and each complex error can be phased to make its product with $b_\omega$ real and nonnegative. Here independent means each error is free within its disk. No probability distribution or dynamical model of the errors is assumed.

We find
$$
\boxed{\sum_{\omega\in\mathcal F}|b_\omega|>10^{1380}.}
$$
For the proof, first continue the **unshifted** trigonometric polynomial $P$ to $[0,T]$. This requires no extension of the physical drive. Let $d=5.6$, $K=4096$ and evaluate at $x_*=(d+T)/2$. The Chebyshev argument there is
$$
w_*=2+\cos(pd)=2-\cos(p(T-d))>1.02,\qquad
|\cos(px_*)|=\cos(p(T-d)/2)>1/2.
$$
Use $0.522<p<0.525$ and the cosine Taylor bounds at these small angles. Thus $z=w_*+\sqrt{w_*^2-1}>1.22$, and $T_K(w_*)=(z^K+z^{-K})/2$. Since $w_*-1<1$,
$$
|P(x_*)|>\frac12\left(\frac{1.22^K}{4K^2}\right)^4 .
$$
This is compatible with $|P|\le1$ on the history itself.

For clarity, a frequency replacement in [the test](REACH.md) is the map
$$
V_j f(x)=f(x)+(\Omega_j^2-\widetilde\Omega_j^2)
\int_x^D\frac{\sin(\widetilde\Omega_j(y-x))}{\widetilde\Omega_j}f(y)\,dy,
$$
with $D=5.5$. The formula holds also for $x>D$ by reversing the integration limits. It gives the same finite exponential sum continued past $D$, by the same oscillator equation and terminal values at $D$. On either $[0,D]$ or $[0,T]$ the increment has sup norm at most $T(2.001\times10^{-8})\|f\|_\infty$. For the composition $V$ of all $N$ maps,
$$
\|V-I\|_\infty\le(1+6.006(2.001\times10^{-8}))^N-1<0.002 .
$$
In particular $\sum |b_\omega|\ge\|\widetilde P\|_{\infty,[0,T]}\ge0.998\|P\|_{\infty,[0,T]}$. This proves the displayed bound including the frequency shifts. Independent moment errors as small as $10^{-1380}$ can therefore give absolute error above one in this normalization. Rescaling the test rescales both the signal and the error.

The [test for approximate matching](ROBUST.md) uses a different polynomial, with much smaller coefficients and stronger assumptions on smoothness near the event.

## The full set of frequencies on a short interval

The same calculation gives a bound on the conditioning of the entire system. For $0<D\le5.6$, take the Gram matrix of the $2N$ signed exponentials on $[0,D]$ with inner product normalized by $1/T$. Its eigenvalues are positive by linear independence. Yet
$$
\boxed{\lambda_{\min}/\lambda_{\max}<10^{-2755}.}
$$
The unshifted $P$ has modulus at most one through $d=5.6$ since $w(x)=1-2\sin(px)\sin(p(d-x))$ stays in $[-1,1]$ there. The same increment estimate for $V$ on $[0,d]$, still integrating to $5.5$, gives $|\widetilde P|\le1.002$ there. Since $\|b\|_2\ge\|b\|_1/\sqrt{2N}$ and every diagonal entry is $D/T$, the Rayleigh quotient gives
$$
\lambda_{\min}\le\frac{\int_0^D|\widetilde P|^2\,dx}{T\|b\|_2^2}
<\frac{D}{T}\,2N(1.002)^2\,10^{-2760},\qquad
\lambda_{\max}\ge D/T.
$$
The synthesis operator has the square roots of these eigenvalues as singular values.

An independent, weaker estimate uses a binomial instead of the endpoint test. Let $m=2N-1$, $y=x-D/2$ and form
$$
F(x)=e^{-imp y}(1-e^{2ipy})^m .
$$
Its frequencies are precisely the signed unshifted set. The modulus is at most $2^m\sin(pD/2)^m$ on $[0,D]$ and reaches $2^m$ on $[0,T]$. Replace the frequencies using $V$ with upper integration limit $D$ for each case. The sup norm of $VF$ is at most $1.002$ times the first bound on the short interval and at least $0.998$ times the second on the long interval. Cauchy–Schwarz gives coefficient norm at least $0.998(2^m)/\sqrt{2N}$. Since each diagonal entry of the Gram matrix is $D/T$, the Rayleigh quotient gives
$$
\frac{\lambda_{\min}}{\lambda_{\max}}\le
2N(1.002/0.998)^2\sin(pD/2)^{2m}.
$$
At $D=5.5$ and $D=5.6$, $\sin(pD/2)=\cos(p(T-D)/2)$ is below $0.992$ and $0.995$, giving upper bounds $10^{-224}$ and $10^{-138}$, respectively.

The [exact arithmetic checks](check_condition.py) use rational powers to avoid underflow and overflow. The [literature comparison](SOURCES.md) relates these estimates to Fourier extension and spectral concentration. Exact moment equality remains a useful mathematical hypothesis. For approximate equality, correlated errors, bounds on the drive, or a different test may be much more informative.
