# How many modes carry the work on the center history?

For the center launch at memory rate $\Lambda=100$, the first 256 modes recover
**78.76%** of the comoving work at conformal time $\eta=0.0031$ and **99.32%**
at the first radius minimum. A check only at that minimum would miss much
of the early discrepancy. Both readouts exceed 99.98% at 16,384 modes.

These percentages use the same prescribed drive for every mode count. They
measure the reservoir response along one continuum history. Feedback could
change that history. No finite mode count for a turn follows from this test.

## Frequency calculation

Set $c=a/4.7$, $d\eta=dt/c$, and freeze $f=dG/d\eta=g(\phi)c u$ from
[the center solution](bath.py). For a readout $b<T=6$ let $w(s)=f(b-s)$
on $[0,b]$ and zero on $(b,T]$. Define

$$
\Omega_n=2\pi(n+1/2)/T,\qquad
\lambda_n^2=\frac{4\Lambda^2}{T(\Omega_n^2+\Lambda^2)},\qquad
F_n=\int_0^T w(s)e^{-i\Omega_n s}\,ds.
$$

With zero initial momentum and displacement from equilibrium, the oscillator
equations give $(\Omega_n q_n-\lambda_n G,p_n)=-\lambda_n(\Re F_n,\Im F_n)$.
Thus the first $N$ modes give comoving energy and response

$$
E_N=\tfrac12\sum_{n=0}^{N-1}\lambda_n^2|F_n|^2,\qquad
Z_N=\sum_{n=0}^{N-1}\lambda_n^2\Re F_n.
$$

The scalar acceleration contribution is $-g Z_N/c^4$. Energy grows with
the number of included modes at fixed history and time. The signed response
can overshoot.

### Truncation for a fixed history

The infinite cosine series has kernel

$$
K_{\rm comb}(s)=\sum_{m\in\mathbb Z}(-1)^m\Lambda e^{-\Lambda|s+mT|}
=\Lambda\frac{e^{-\Lambda s}-e^{-\Lambda(T-s)}}{1+e^{-\Lambda T}}
\quad(0\le s\le T).
$$

The first equality follows by expanding the alternating image sum in
half-integer frequencies. The Fourier transform of $\Lambda e^{-\Lambda |s|}$
is $2\Lambda^2/(\Lambda^2+\omega^2)$ and the positive and negative modes
combine into a cosine. For $b<3.3$ the kernel discrepancy from the exponential
on $[0,b]$ is at most $\epsilon=2\Lambda e^{-\Lambda(T-b)}<10^{-114}$.
To compare with the continuum, add $\epsilon\|w\|_1$ to the absolute response
bound and $\epsilon\|w\|_1^2/2$ to the absolute energy bound.

Multiplication by a unit phase reduces the shifted Fourier basis to the usual
one. Parseval and reality of $w$ then give the omitted squared norm

$$
D_N=\tfrac T2\int_0^T w^2\,ds-\sum_{n<N}|F_n|^2
=\sum_{n\ge N}|F_n|^2,
$$

where sums here start at nonnegative indices. Decreasing weights and
Cauchy–Schwarz yield

$$
0\le E_{\rm comb}-E_N\le\tfrac12\lambda_N^2 D_N,\qquad
|Z_{\rm comb}-Z_N|\le \frac{\Lambda^2 T}{\pi^2}\sqrt{\frac{D_N}{3N^3}}.
$$

The last inequality uses the convex midpoint estimate
$\sum_{n\ge N}(n+1/2)^{-4}\le\int_N^\infty x^{-4}dx$ for $N\ge1$.

## Two readouts

$E,Z$ below denote the continuum values computed for the same piecewise
linear input as the Fourier calculation. Columns headed “bound” are numerical
evaluations of the truncation formulas above. They exclude sampling and
roundoff errors.

| Readout $b$ | $E$ | $Z$ | First $N$ at 99% of $E$ | First $N$ at 99.9% |
|---|---:|---:|---:|---:|
| 0.0031 | 6.86299733e−8 | 0.0036717760 | 2,752 | 8,480 |
| 3.242273 (minimum) | 3.39277736e−4 | 0.0025883660 | 211 | 432 |

| Readout | $N$ | $E-E_N$ | Energy bound | $Z-Z_N$ | Response bound |
|---|---:|---:|---:|---:|---:|
| Early | 64 | 4.23e−8 | 2.71e−6 | 2.27e−3 | 2.36e−2 |
| Early | 256 | 1.46e−8 | 4.70e−7 | 7.82e−4 | 2.92e−3 |
| Early | 1,024 | 2.97e−9 | 3.02e−8 | 1.61e−4 | 3.48e−4 |
| Early | 4,096 | 3.45e−10 | 1.31e−9 | 1.73e−5 | 3.60e−5 |
| Early | 16,384 | 8.31e−12 | 2.03e−11 | −7.07e−8 | 2.24e−6 |
| Minimum | 64 | 1.16e−5 | 4.96e−5 | −1.78e−4 | 1.01e−1 |
| Minimum | 256 | 2.29e−6 | 5.25e−6 | −1.44e−5 | 9.75e−3 |
| Minimum | 1,024 | 2.46e−8 | 5.71e−8 | 3.74e−7 | 4.78e−4 |
| Minimum | 4,096 | 2.21e−10 | 4.35e−10 | −5.27e−9 | 2.08e−5 |
| Minimum | 16,384 | 4.16e−13 | 5.96e−13 | −4.19e−11 | 3.84e−7 |

## Does the same truncation capture quantum work fluctuations?

For the [two-measurement work calculation](QUANTUM.md) in the initial
vacuum, define $V_N=\operatorname{Var}(W_N)/h$ where $h$ is the effective
action density. The transform above differs from the forward transform
only by a phase. Weighting each retained energy by its frequency gives

$$
V_N=\tfrac12\sum_{n<N}\Omega_n\lambda_n^2|F_n|^2,\qquad
0\le V_{\rm comb}-V_N\le\tfrac12\Omega_N\lambda_N^2D_N
\quad(\Omega_N\ge\Lambda).
$$

The bound uses the decrease of $\omega/(\omega^2+\Lambda^2)$ above
$\Lambda$. With $M=16{,}384$, the higher frequencies matter more for
variance than for mean work.

| Readout | $V_M$ | Upper estimate for omitted $V$ | $V_{256}/V_M$ |
|---|---:|---:|---:|
| Early | 1.77593e−5 | 3.49e−7 | 26.35% |
| Minimum | 5.32226e−3 | 1.03e−8 | 83.50% |

Even at the minimum, 256 modes miss about one sixth of the vacuum variance
present in the larger comb. These are comparisons at fixed frequency
spacing. The exponential kernel image estimate for mean work does **not**
bound the comb-to-continuum variance error with its extra frequency factor.
The variance in physical units still depends on the unknown $h$.

## Replay and checks

From this directory run `../../.venv/bin/python -B spectrum.py`.
[The script](spectrum.py) interpolates the center trajectory by cubic splines
on separate solver segments and samples in lookback time with spacing
$\Delta=T/P$ for $P=2^{21},2^{22}$. It integrates the linear interpolant using odd
bins of a length $2P$ real FFT. At $x=\Omega_n\Delta$ an interior linear hat has
transform factor $\Delta[\sin(x/2)/(x/2)]^2$. The endpoint at zero contributes
only a half hat with transform $\Delta[1-\cos x+i(\sin x-x)]/x^2$.

Independently, on each forward interval with $f=a+d\xi$ and $0\le\xi\le1$,
the continuum solution at $r=\Lambda\Delta$ is

$$
Z(\xi)=Z_i e^{-r\xi}+a(1-e^{-r\xi})+d\,[\xi-(1-e^{-r\xi})/r].
$$

The code integrates $\Delta\int_0^1 fZ\,d\xi$ analytically and checks both
methods on a separate ramp. At both resolutions the four threshold counts
agree. On the finer grid the work differs from direct ODE integration by
$-4.54\times10^{-15}$ early and $+3.61\times10^{-14}$ at the minimum.
The grid change in the latter work is $1.17\times10^{-12}$, larger than the
last tabulated energy gap. That gap compares two calculations on the identical
interpolant. It cannot certify the original trajectory to that precision.
