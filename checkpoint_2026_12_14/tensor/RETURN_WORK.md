# The reservoir really gives work back

The [echo impulse](ECHO.md) compares two response functions driven by one history. To show actual energy return, one must also exceed the positive response of the exponential filter. For the finite spectrum and all launches of that proof, let $J=[5.9,6.056]$ in conformal time from cutoff. Then
$$
\boxed{\displaystyle
\int_J[-E_b'(\eta)]_+\,d\eta > 1.8\times10^{-7}}
$$
in the comoving model units, where $E_b$ here denotes reservoir energy as in the [action](../../checkpoint_2026_12_13/bath/ACTION.md) and $[z]_+=\max(0,z)$. This lower bound counts the energy given back during negative-power portions of $J$. The net change across all of $J$ may include positive work. The shell is expanding throughout $J$.

## Control before the echo

Continue with the notation and [proved time window](ECHO.md). From shoulder exit through $J$, $g=\sqrt8$, $0.966<c<1.224$ and $\delta=Z_N-Z\le0.0025(0.162)$. The forward cone gives $0\le z=Z/P\le22$ with $P>0$. In conformal time,
$$
z'=100(g/c^2-z)+gz^2-\frac{z}{P}(c^4 F_s-g\delta).
$$
The final parentheses are positive. On $4\le z\le22$ the remaining convex quadratic is below $-50$ by the endpoints. Since shoulder exit occurred before $\eta=0.046$, by $\eta=0.41$ we have $Z\le4P$ and this bound persists. Hence
$$
0.79u<L_*=P-gZ/100\le c^3 u .
$$

Before $\eta=5.9$ the kernel $K_6$ has integrated mass up to the current lag below $\exp(-10)$. Thus from shoulder exit to that time $\delta\ge-0.162(0.0025+2^{-10})$. Using $L_*\le c^3u$ and $\dot L_*=c^3 F_s-g\delta/c-8u$ gives
$$
\dot L_* \le 0.01632-4.36 L_*.
$$
Proper time elapsed from shoulder exit exceeds $0.966(5.9-0.046)$ and initially $L_*<0.028$. Thus at $\eta=5.9$,
$$
L_*<0.01632/4.36+0.028(2^{-24})<0.00375,\quad
P<0.00424,\quad Z<4(0.00424).
$$
In the other direction, for $\eta\ge0.41$ the upper bound on $\delta$ gives $\dot L_*\ge0.00586-11L_*$. By $J$ more than one additional proper time unit has elapsed, so $L_*>0.00586(1-2^{-11})/11>0.0005$ throughout $J$. The drive obeys $f=gP/c^2>0.0009$.

## A short impulse forces negative power

Suppose $\int_J[-Z_N]_+\,d\eta\le0.0002$. From $P'=c^4F_s-g Z_N$ we obtain
$$
P<0.00424+0.156(0.018)+2.829(0.0002).
$$
This implies $gP/c^2<0.024$ on $J$. The filter equation $Z'=100(gP/c^2-Z)$ and initial estimate then give $Z<0.024$ there.

Take $I=[5.99,6.056]\subset J$. For each early drive time $\eta_0\in[0,0.046]$ the center $\eta_0+6$ of its returned kernel lies inside $I$. Its distances to both ends are at least 0.01 and one distance is at least 0.033. Thus the integrated weight on $I$ is greater than $2-1/2.7-1/8$ using $\exp(1)>2.7$ and $\exp(3.3)>8$. Early drive area is at least 0.00123. Consequently
$$
\int_J[-Z_N]_+\,d\eta \ \ge\ -\int_I Z_N\,d\eta
> (2-1/2.7-1/8)(0.00123)
-0.066[0.024+0.0025(0.162)]>0.0002 .
$$
This contradicts the assumption. Since $E_b'=f Z_N$ the lower bound on $f$ proves the result. The [checker](check_work.py) verifies the scalar inequalities using rational arithmetic.
