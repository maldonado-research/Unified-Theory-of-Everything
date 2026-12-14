# More than one return time

The [net work estimate](NET.md) uses the same material and scalar field as the [finite oscillator construction](../../checkpoint_2026_12_13/bath/TURN.md). Here is an explicit family for which the first turn and [continued expansion](../tensor/ECHO.md) still hold. Time in the spectrum is conformal time from cutoff. Each oscillator starts at equilibrium with zero velocity.

## Parameters

Take any finite collection of groups with positive fractions $\alpha_i$ summing to one, $5.994\le T_i\le6.006$, $N_i\ge16384$. In group $i$, for $n=0,\ldots,N_i-1$, use
$$
\Omega_{in}=(n+1/2)\frac{2\pi}{T_i},\qquad
w_{in}=\frac{4\alpha_i\,100^2}{T_i(\Omega_{in}^2+100^2)} .
$$
Here $w$ is a **squared** coupling. One may also independently add at most $10^{-8}$ in absolute value to each frequency and change each $w$ by at most $10^{-8}$ of itself, with either sign. Use the resulting positive weights and frequencies throughout the [oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md). Their kernel $K$ is the sum of the corresponding weighted cosines. The local energy balance still holds with the same work law and nonnegative reservoir energy.

For example take two equally weighted groups at $T_1=6$ and $T_2=6+\sqrt2/250$ with no individual shifts. The ratio of the fundamental frequencies is irrational. The kernel has no exact positive period, since the independent positive-frequency exponentials in this finite sum would all have to repeat. Yet the net work bound holds. This example distinguishes a finite return from exact recurrence. The spread across groups is at most one part in a thousand on either side of six. The additional allowance for independent errors is much smaller. Neither tolerance is claimed optimal.

## Two kernel estimates

Write $K_t(z)=100\exp(-100|z-t|)$ and $Q(z)=\sum_i\alpha_i K_{T_i}(z)$. The bounds required are
$$
\int_0^{5.5}|K-K_0|\,dz<0.001,\qquad
\int_0^{10.69}|K-K_0+Q|\,dz<0.0025.
$$
Work first with one group of unit fraction before the independent errors. By the [Fourier expansion](../../checkpoint_2026_12_13/bath/TURN.md) the infinite sum is the alternating train of images separated by $T_i$. In the shorter integral keep only the central image. In the longer keep also the first image at positive lag, which enters negatively. Every omitted center is at least 0.494 or 1.298 away, respectively. Geometric summation bounds omitted images in the two integrals by $4 L\,100\,2^{-j}$ for $(L,j)=(5.5,49),(10.69,129)$.

For the removed high frequencies, midpoint convexity for the absolute sum and summation by parts for the oscillating sum give the pointwise bound
$$
\min\left(0.373,\frac{0.0000228}{|\sin(\pi z/T_i)|}\right).
$$
Indeed, with $C=6.006\cdot100^2/3.14^2$ the two numerators are bounded by $C/(N_i-1/2)$ and $C/N_i^2$. Use distance to the nearest multiple of $T_i$ divided by 3.003 as a lower bound on the sine magnitude. Use the absolute sum below distance 0.0001. For the shorter integral there is one full half interval adjacent to a zero and one partial interval ending at least 0.494 from the next zero. For the longer there are three full halves and a partial one ending at least 1.298 away. Thus the two tail integrals are bounded by
$$
j_0(0.373)(0.0001)+3.003(0.0000228)B,
\qquad (j_0,B)=(1,13),(3,32.5).
$$
Here $\log(3.003/0.0001)<10.5$ and the two partial intervals cost logarithms below 2.5 and 1. Averaging preserves the inequalities.

The sum of the unperturbed weights is below 101. Even the infinite train at zero is at most 100 by the alternating series. Using $|\cos x-\cos y|\le|x-y|$, the additional integrated cost through lag $L$ is at most $101\cdot10^{-8}(L+L^2/2)$. Including this term, both bounds hold with room to spare. [Exact arithmetic](check_spectrum.py)

## Applying the earlier proofs

The short estimate gives the original first turn with the same launch and shoulder bounds. For the subsequent 5.5 units of proper time, replace the single positive kernel $K_6$ used in [the expansion proof](../tensor/ECHO.md) by $Q$. The only properties needed for expansion are its nonnegativity, total mass two on the whole line, and integrated mass at lags from zero to 5.7 below $\exp[-100(5.994-5.7)]<2^{-29}$. In particular $0.162(5.7)2^{-29}<10^{-8}$, as required in the displacement estimate. The cone, pressure and expansion bounds therefore continue to hold. The net work proof uses its own weighted estimate for the shifted images. It does not assume the old impulse window applies unchanged.

## A numerical check of the series

For an unperturbed group of 16,384 frequencies, the checker also synthesizes the cosine sum over two return intervals with an inverse real Fourier transform. Only odd frequency bins carry weight. The two grids use 262,144 and 524,288 steps per return interval. Trapezoidal sums on the finer grid give the following approximate integrated absolute errors. Integration stops at the first grid point at or beyond each specified lag.

| Group time | Through 5.5 | Through 10.69 with the shifted image |
|---|---:|---:|
| 5.994 | 0.0001822 | 0.0004772 |
| 6 | 0.0001824 | 0.0004780 |
| $6+\sqrt{2}/250$ | 0.0001826 | 0.0004788 |
| 6.006 | 0.0001827 | 0.0004788 |

Changing grids moves each integral by less than 0.0000021. The grid difference is a numerical comparison only. The analytic estimates above cover the parameter intervals and independent errors.
