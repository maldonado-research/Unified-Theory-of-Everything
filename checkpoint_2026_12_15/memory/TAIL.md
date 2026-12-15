# What the fast oscillators can change at the turn

The missing high frequencies oscillate rapidly against a smooth input. Taking absolute values before integration loses much of this cancellation. For the [guarded homogeneous launches](../../checkpoint_2026_12_13/bath/TURN.md) we obtain the following bounds **on the same trajectory**, evaluated at its first radius minimum. Use any [finite mixture](../../checkpoint_2026_12_14/net/SPECTRA.md) with $5.994\le T_i\le6.006$ and $N_i\ge16384$, here **without independent shifts** of individual frequencies or couplings.

| Absolute difference from the exponential filter on that drive | Upper bound |
|---|---:|
| Reservoir response $Z$ | $1.7\times10^{-10}$ |
| Its contribution $-gZ/c^4$ to proper scalar acceleration | $5.6\times10^{-10}$ |
| Response derivative in conformal time | $2.5\times10^{-6}$ |
| Response derivative under unit fractional stretch of all lags at fixed integration measure and source | $1.1\times10^{-5}$ |
| Comoving reservoir work | $6.5\times10^{-12}$ |

The first line sharpens the earlier $0.000162$ bound **at this event**. The drive can be the one produced with feedback by the finite spectrum or the exponential response. Both filters must be applied to that identical input. These estimates alone give no precision guarantee for comparing two different trajectories or for a small gravitational echo. The clock stretch probes one direction of the linear response. The angular perturbations require a history-dependent clock and force.

## Two signed primitives

Set $b=\eta_{\rm turn}$, $d\eta=dt/c$, $f=cgu$ and let $s$ denote conformal lag. The [geometric bounds](../return_wave/GEOMETRY.md) and $0.966<c\le1$ imply $2.85<b<4.2$. With $K_e=100e^{-100s}$ on positive lags, $Z_e=K_e*f$. Work with a unit fraction in one group. The infinite series has noncentral images bounded in absolute value by $200e^{-179}$ through lag 4.2 by the [image formula](../../checkpoint_2026_12_13/bath/SPECTRUM.md). To obtain $K_e-K_N$, subtract the signed image terms from the omitted positive-frequency tail $C_0$. Write
$$
 \Omega_n=2\pi(n+1/2)/T,\qquad
 w_n=\frac{40000}{T(\Omega_n^2+10000)},\qquad
 C_p(s)+iS_p(s)=\sum_{n\ge N} \frac{w_n}{\Omega_n^p}e^{i\Omega_n s},
 \quad M_p=C_p(0).
$$
For $G$ piecewise smooth with $G(0)=0$, use $S_1'=C_0$, $C_2'=-S_1$. If $G$ has interior jumps at $x_j$, denote its ordinary derivative on the pieces by $G'_r$. Integration by parts gives
$$
\begin{aligned}
 (C_0*G)(b)&=\int_{(0,b)} S_1(b-x)\,dG(x)\\
 &= M_2 G'_r(b-)-C_2(b)G'_r(0+)
 -\int_{(0,b)} C_2(b-x)\,dG'_r(x)
 +\sum_j S_1(b-x_j)[G]_j .
\end{aligned}
$$
The Stieltjes measures include the jumps of the indicated functions. For instance the [tangent response](KERNEL.md) can use $G(x)=v(x)+(\zeta(b)-\zeta(x))f'(x)$ in the convention where $v$ is the drive variation and $\zeta$ is the clock change. The jump term matters at changes of the coupling slope. For continuous drives there is a local term $M_2G'(b)$ of order $N^{-3}$. A unit ramp starting $z$ units before observation gives $M_2-C_2(z)$ exactly for the tail. Even very smooth data near observation need not eliminate this local term.

Put $D_p=(10000T/\pi^2)(T/(2\pi))^p$ and $a_n=w_n/\Omega_n^p$. Convex midpoint comparison with $D_p(n+1/2)^{-p-2}$ gives $M_p\le D_p/[(p+1)N^{p+1}]$. For $\sigma=|\sin(\pi s/T)|>0$, summation by parts gives
$$
 |C_p+i S_p|
 \le \min\left\{M_p,\frac{a_N}{\sigma},
 \frac{a_N}{2\sigma}\left(1+\frac{p+2}{2N\sigma}\right)\right\}.
$$
Indeed consecutive phases have partial sums bounded by $1/\sigma$. For the third estimate multiply the series by $1-e^{2\pi i s/T}$, exposing the first coefficient and a series in the first differences. Those differences decrease in magnitude by convexity, since $\Omega_n^{-p}$ and $1/(\Omega_n^2+10000)$ are nonnegative, decreasing and convex there. The first drop is at most $(p+2)a_N/N$ by differentiating in continuous $n$. Apply the preceding partial sum bound again.

| Primitive | Bound on $M_p$ | Bound on $a_N$ | Supremum bound at lags 2.8–4.2 | At lags 1.05–4.2 | Integrated absolute bound through 4.2 |
|---|---:|---:|---:|---:|---:|
| $S_1$ | $1.086\,10^{-5}$ | $1.326\,10^{-9}$ | $8.3\,10^{-10}$ | $1.4\,10^{-9}$ | $4.8\,10^{-8}$ |
| $C_2$ | $4.23\,10^{-10}$ | $7.74\,10^{-14}$ | $4.85\,10^{-14}$ | $8\,10^{-14}$ | $2.8\,10^{-12}$ |

For the two lag ranges use $\sigma>0.8,0.5$, respectively. For the integral use $M_p$ to $10^{-4}$ and $\sigma\ge2\min(s,T-s)/T$ thereafter. The sum of the two logarithms is below 11.5. The same inequalities apply to positive mixtures by averaging.

## Why a pointwise tangent can alternate under refinement

Fix $T$, a readout $0<b<T$ and **one** history independent of $N$, with $G(0)=0$, finitely many jumps and $G'_r$ of bounded variation. Compare to the infinite train, leaving the tiny noncentral images in that reference. Then
$$
\boxed{\frac{(C_0*G)(b)}{M_2}
=G'_r(b-)+\frac{3\pi}{T}\sum_j
   \frac{\cos(2\pi N z_j/T)}{\sin(\pi z_j/T)}[G]_j+o(1),\qquad z_j=b-x_j.}
$$
Indeed $M_2\sim D_2/(3N^3)$ by integral comparison. For each $0<z<T$, $C_2(z)/M_2\to0$ by summation by parts. Its absolute value is bounded by one, so dominated convergence applies against $|dG'_r|$ on the open interval. For $p=1$ the first term from the phase difference argument above is
$$
 \frac{a_N e^{2\pi i(N+1/2)z/T}}{1-e^{2\pi i z/T}}
 =\frac{i a_N e^{2\pi iNz/T}}{2\sin(\pi z/T)} .
$$
The remainder is $O_z(N^{-4})$ and $a_N/(2M_2)\to3\pi/T$. Taking the imaginary part proves the formula.

For the continuous drive $f$ this gives just $f'(b-)$ in the limit. The tangent input above can jump at both shoulder joins because $g_\phi$ changes. With continuous states its jump there is
$$
 [G]_j=c_j u_j [g_\phi]_j
 \big(\chi_j+(\zeta(b)-\zeta(x_j))c_j u_j\big) .
$$
A third-order decay bound need not yield a single leading coefficient for the pointwise tangent. For example, a unit step at lag $T/5$ gives two distinct subsequential limits even for successive doublings $N=2^k$. With $T=6$ they are about $0.826$ and $-2.162$. This synthetic example tests a mechanism. It does not determine which cancellations occur on the actual marker orbit or after integration in the equations of motion.

## Bounds on the actual inputs

Use primes here for conformal derivatives, dots for proper derivatives and $\operatorname{Var}$ for total variation. Let $\eta_s$ be shoulder exit. The [launch estimates](../../checkpoint_2026_12_13/bath/TURN.md) give $|H|<0.017$, $|\dot H|<0.2$ by the evolution law, $|f|\le0.162$ and $\|K_N\|_1<1.001$ on this interval. Thus $|Z_N|<0.163$ and
$$
 \operatorname{Var} Z_N\le1.001\operatorname{Var} f
$$
on each prefix by $f(0)=0$ and convolution with $f'$. These bounds include the exponential case. In what follows $Z_N$ stands for the filter driving the background.

**Drive variation.** We use $\operatorname{Var}_{[0,\eta_s]} f<0.5$ and $\operatorname{Var}_{[0,b]} f<0.85$.

- Before the crest $g=1$. The store $X=c^2x$ decreases while positive since $\dot X=-0.01X-Bu$ when $X\ge0$, with $B$ the nonnegative transfer profile. The integrating factor $e^{0.01t}X$ is nonincreasing even if $X$ becomes negative. Until the first zero of $X$ or transfer exit, the negative variation of $u$ is at most $(2.12+0.175)0.0165$ by the cubic potential slope for $\phi\le0.00004$ and the force bound. From there to the crest the positive variation is at most $0.175(0.044)$ because the store force is nonpositive or off. The sum of both variations is below $2(0.162)+2[(2.12+0.175)0.0165+0.175(0.044)]<0.416$.
- On the shoulder $0<u<0.028$, $|\dot u|<0.5$, and its duration is below $0.004$. Here $g$ increases from 1 to $\sqrt8$ and through exit $c\ge c_s=4.69/4.7$. The product rule for variation gives the first bound.
- After exit $0<u<0.035$, $g=\sqrt8$, $-V_\phi<0.008$ and $Z_N\ge-0.000162$ by the exponential comparison and positive drive. Thus $\operatorname{Var}u<0.028+2(4.05)(0.008+3(0.017)0.035+\sqrt8(0.000162)/0.966^4)<0.112$. Using $1-c<0.034$ gives the second bound.

**Variation of the drive derivative.** By the homogeneous equations,
$$
 f'=c^{-2}XB + c^2 g_\phi u^2-c^2g V_\phi-2cHf-c^{-2}g^2 Z_N .
$$
The store acts only where $g=1$. Through shoulder exit the variations of the five terms are bounded respectively by $2640,198,32,0.1,6$, giving $\operatorname{Var} f'<2900$ up to exit **including** the derivative jumps at both shoulder endpoints.

1. The [profile](../../checkpoint_2026_12_12/autonomous/MODEL.md) has a bump of height at most $0.161(30/16)/0.0000384$ and a starter of height at most $50$. For each part express the positive factors in $c^{-2}e^{-0.01t}B$ separately as integrals of their superlevel indicators. Each superlevel set is an interval, since each factor is monotone or a single bump on a forward trajectory. Their intersection is an interval too. The monotone $e^{0.01t}X$ there lies between $-0.004e^{0.01(0.0165)}$ and $0.162$ by the transfer exit bound. For a monotone function restricted to an interval and zero outside, variation is at most twice the sum of these absolute extrema. Multiply by $c_s^{-2}$ and the sum of both heights.
2. On the shoulder $g_\phi=7/(2g\,0.00003)$ decreases. Its variation including the two jumps is at most twice the maximum. Apply the product rule with the bounds on $u$ and $c$ above.
3. The cubic slope rises from zero to $15.9$ and falls to zero. The shoulder slope is the product of a decreasing positive scale below $0.008$ and an increasing factor in $[0,1]$, with a minus sign. Its variation is below $0.016$.
4. Use the drive and $H$ bounds and $\operatorname{Var}H<0.2(0.044)$.
5. The factor $g^2/c^2$ is nondecreasing, and the variation inequality for $Z_N$ applies.

On $(\eta_s,b]$ the first two terms vanish. Here $c^2|V_\phi|$ decreases, $cH$ increases and $\operatorname{Var} Z_N<0.851$. The three remaining terms give $\operatorname{Var}_{(\eta_s,b]} f'<10$.

**Near the minimum.** For $\eta\ge1.5$, the [filtered momentum argument](../scalar/MATERIAL.md) gives $P=c^3u<0.001214$, $|Z_N|<0.00502$. Indeed $t\ge0.966(1.5)$ makes the transient factor for the upper bound on $L$ smaller than $2^{-15}$ and $Z_e/P\le4$ already holds. Consequently $f<0.0038$ and $|f'|<0.044$, using $Z_N\ge-0.000162$ for the upper sign. For $\eta\ge1.8$ split $Z_N'=K_N*f'$ at input time $1.5$. On the older part the lag exceeds $0.3$ so $|K_N|<0.00024$ by the $p=0$ tail estimate with $\sigma>0.15$, $a_N<0.0000228$ and the image bound. On the later part use $1.001(0.044)$. Thus $|Z_N'|<0.045$. Differentiating the last three terms in $f'$ gives $|f''|<0.5$ on $[1.8,b]$.

## Combining the estimates

Split the input at $\eta_s,1.8$. The corresponding older lag ranges begin above $2.8,1.05$. For $f$ and $f'$ the signed primitive formulas give
$$
\begin{aligned}
 |(C_0*f)(b)| &\le 0.044 M_2+2900(4.85\,10^{-14})+10(8\,10^{-14})+0.5(2.8\,10^{-12}),\\
 |(C_0*f')(b)| &\le 2900(8.3\,10^{-10})+10(1.4\,10^{-9})+0.5(4.8\,10^{-8}).
\end{aligned}
$$
Here $f(0)=f'(0)=0$. The derivative in the second line acts on the fixed history up to the readout. For a fractional lag stretch, differentiate $\int_0^b K((1+\epsilon)(b-x))f(x)\,dx$ at zero and integrate by parts. The resulting input is $G=(b-x)f'-f$. Thus the $S_1$ estimate uses $dG=(b-x)df'-2f'dx$. It costs at most $4.2$ times the second line plus $2[0.85(1.4\,10^{-9})+0.044(4.8\,10^{-8})]$.

Finally use the [fixed-drive work identity](../../checkpoint_2026_12_13/bath/SPECTRUM.md). With $F_n=\int_0^b e^{-i\Omega_n x} f(x)\,dx$, two integrations by parts give $\Omega_n|F_n|\le0.0038+(2910+0.044)/\Omega_n<0.174$ on the omitted frequencies. Hence the omitted work is at most $M_2(0.174)^2/2$. Each image correction in these bounds costs less than $10^{-45}$.

The [arithmetic check](check_tail.py) tests the constants with rational bounds and compares the numerical ramp transfer and derivative with their exact primitive estimates. Independent individual frequency and weight shifts require extra error terms. The estimates exploit the unshifted frequency lattice and the quiet preparation.
