# Can a calibrated launch separate the two spheres?

**Yes in the linear equations, with a very small signal.** At squared lapse $x=1.005$ the first odd preparation gives a fractional change of $1.47\times10^{-10}$. A single combination of two odd weights can make the baseline leading coefficient exactly zero. At that radius an error of only $5.68\times10^{-12}$ in the mixing coefficient can remove the guarantee of separation. These are calculations for ideal launches inside matter and exact leading coefficients extracted outside.

## Two tables for the same static pair

Compare the [finite spheres](../../checkpoint_2026_12_30/phase/SPHERE.md) at $\alpha=1/8$ and $\alpha=0$ in that order. The clock has unit lapse at the center, and $8\pi G=c=1$. The static density, pressure and geometry coincide. Write $x=N^2$, $y=Y(x)=r^2$, $a=6/5$. The 40 data rows use $x_i=1+i/200$, $i=1,\ldots,40$. Each row places the outer edge of an internal preparation at a different radius. The column labelled **core_fraction** is $r/\sqrt{Y(a)}$. The contrast stops at $r\simeq1.02918$ while the whole sphere extends to $r\simeq5.61824$. The lapse squared at infinity is $N_\infty^2=2/F(R)\simeq2.28526525$.

The [material table](front.csv) uses [odd weights](FRONT.md) $a_j(v)=v^{2j-1}(1-v^2)$, $j=1,2$, optical edge power $p=2$ and coefficient one. **base1**, **base2** are the baseline moments $B_j=m_j^{(0)}$ and **change1**, **change2** are $D_j=m_j^{(1/8)}-B_j$. They already include $1/8$. The [vacuum formula](VACUUM.md) gives **far1**, **far2** as $K D_j$ with $K=-r x/(8N_\infty^4)$. These multiply $U_\infty^2$ in the difference of $r$ times the linear tidal shear, after suppressing the fixed angular tensor. The final column is the change in the ratio of the two total coefficients.

The [geometric table](geometry.csv) uses [initial extrinsic curvature](GEOMETRIC.md) with $p=3$ and coefficient one. It records $I=\int(1-v)^{-2}\,d\mu$ for the baseline, its change $\Delta I$, that change divided by baseline $I$, and $-r x\Delta I/(32N_\infty^5)$ multiplying $U_\infty^3$. The fractional change in $I$ does **not** measure the fractional change in the whole emitted wave. There is a common geometric pulse. See [the profile sum rules](SUM_RULES.md). Neither table contains a strain history.

## One combined preparation or two readings

At a fixed launch radius let $c=B_2/B_1$. Choose the single radial velocity weight $a_2-ca_1$ with the same envelope. This remains odd and preserves the initial stress. The baseline leading tidal coefficient is zero, and the other is $K M$ with

$$
 M=D_2-cD_1,\qquad
 R_0=c,\qquad R_1=\frac{B_2+D_2}{B_1+D_1},\qquad
 \Delta R=R_1-R_0=\frac{M}{B_1+D_1}.
$$

This nulls only the leading coefficient. Later powers of delay need not cancel. The code evaluates $D_j$ directly from the pressure difference and uses the last expression for $\Delta R$. Subtracting two rounded ratios would lose small contrasts, including row 36.

| Row | $c$ | $M$ | $K M$ | $\Delta R$ |
|---:|---:|---:|---:|---:|
| 1 | 0.12224115 | $-2.5312\times10^{-14}$ | $9.3583\times10^{-17}$ | $-1.1362\times10^{-11}$ |
| 5 | 0.11937070 | $1.1593\times10^{-14}$ | $-9.8192\times10^{-17}$ | $6.1788\times10^{-12}$ |
| 36 | 0.09786743 | $-7.2148\times10^{-23}$ | $1.9751\times10^{-24}$ | $-1.5558\times10^{-19}$ |

The displayed $c$ is rounded far too coarsely for the launch. The largest sampled $|K M|$ is $9.8974\times10^{-17}$ at row 6. The largest sampled $|\Delta R|$ occurs at row 1.

**Mixing error in a single launch.** If the actual multiplier is $c+e$ with $|e|\le h$, divide out the known $K$. The possible baseline outputs are centered at zero with half-width $B_1h$. The other outputs are centered at $M$ with half-width $(B_1+D_1)h$. With no other errors they are disjoint exactly when

$$
 h<\frac{|M|}{2B_1+D_1}.
$$

At row 1 the threshold is $5.68125\times10^{-12}$ in absolute units of $c$.

**Gain in two launches.** A common nonzero multiplicative gain cancels from their ratio. If the two gains independently differ from a common positive scale by fractions bounded by $\eta<1$, a true ratio $R$ can produce any value from $R/s$ through $Rs$, $s=(1+\eta)/(1-\eta)$. These intervals are disjoint exactly when

$$
 \eta<\frac{|\Delta R|}{(\sqrt{R_0}+\sqrt{R_1})^2}.
$$

At row 1 this is $2.32379\times10^{-11}$ per reading. Equality allows overlap in both tests. Both assume known model profiles and no additive errors. Uncertainty in launch location, wave extraction, finite amplitude and resolving the arrival time would require further analysis.

## Sign checks independent of the sampled profile

[Interval integration](check_bounds.py) encloses the continuum integrals at three exact squared lapses. These are deliberately broad bounds. They certify two reversals of each contrast as the edge moves, by continuity. They do not locate all the zeros.

| Row | $D_1$ | $D_2$ | $\Delta R$ | $\Delta I$ |
|---:|---:|---:|---:|---:|
| 1 | $[2.17,4.35]\,10^{-13}$ | $[0.990,1.96]\,10^{-14}$ | $[-1.54,-0.729]\,10^{-11}$ | $[0.756,1.73]\,10^{-11}$ |
| 5 | $[-2.04,-0.416]\,10^{-13}$ | $[-5.87,-0.337]\,10^{-15}$ | $[0.240,1.01]\,10^{-11}$ | $[-1.29,-0.281]\,10^{-11}$ |
| 36 | $[0.304,1.52]\,10^{-21}$ | $[0.626,3.51]\,10^{-24}$ | $[-3.18,-0.617]\,10^{-19}$ | $[0.467,1.62]\,10^{-18}$ |

Here is how the enclosures avoid taking small differences of approximated radii. At integration coordinate $t$, write $D=m/r^3$ for the background mass variable. Since density decreases from one, $\rho(t)/6\le D\le1/6$. The [sphere proof](../../checkpoint_2026_12_30/phase/SPHERE.md) gives $F\ge t^{-2}$, and

$$
 Y'=\frac{F}{t(D+P/2)},\qquad F=1-2YD,\qquad Y(1)=0.
$$

On a cell of width $h=1/2000$ let $y_-,y_+$ enclose $Y$ at its left end. An upper bound $H$ for $Y'$ follows by taking the upper endpoint of $(1-y_-\rho/3)/[t(\rho/6+P/2)]$ on the cell. Thus $Y\le y_++hH$ there. For the lower derivative bound take the larger of the lower endpoints obtained using $F\ge t^{-2}$ and $F\ge1-(y_++hH)/3$, with denominator $t(1/6+P/2)$. Integrate these derivative bounds successively to enclose every increment of $Y$ up to $a$.

At each $x$ use $y=Y(x)$ and sum increments starting there for $g=Y(t)-y$, including the full interval from zero through the current increment inside a cell. The [moment transform](INVERSE.md) uses

$$
 \mathcal A\Delta P(t,y)=\frac{(a-t)^8}{44t^4}[y(y-4g)+g^2],\quad x\le t\le a.
$$

Use $2P(t)$ instead for the baseline through $2$. Put $s=1-x/t$. The $D_1$ integrand multiplies this projected pressure change by $\sqrt x\,s/t^{3/2}$. For $D_2$ multiply further by $3s/4$, or by $3s/4-c$ for $M$. For $\Delta I$ the sole multiplier is $2/x$. The code encloses each integrand over each whole cell, uses 32-decimal interval arithmetic and checks strictly positive denominators. Only after obtaining all intervals does it compare the stored samples. As with any such computational check, the enclosures rely on the arithmetic implementation.

## Replay

Use the [pinned dependencies](../../requirements.txt) from this directory. Both generators write CSV to standard output. The checks read the saved tables without modifying them.

~~~sh
python -B signals.py > /tmp/replayed-front.csv
python -B geometry.py > /tmp/replayed-geometry.csv
python -B check_signals.py
python -B check_particle.py
python -B check_bounds.py
~~~

* [Table refinement](check_signals.py) repeats the DOP853 integration with step caps $1/256,1/512,1/1024$, relative tolerances $5\times10^{-13},10^{-13},5\times10^{-14}$ and 72, 108, 144 Gauss nodes. Maximum relative differences from nonzero saved entries were below $4.7\times10^{-12}$ for the material table and $1.5\times10^{-12}$ for the geometric table. The final zero contrasts are checked separately. Refinement errors need not decrease monotonically at this precision.
* [Direct momentum integration](check_particle.py) uses the [earlier inverse distribution](../../checkpoint_2026_12_30/phase/check_replay.py), a center expansion of order 64 and degree-23 approximation of $Y(t)/t$ at 72 decimal digits. It integrates the signed change separately, with 48 Chebyshev nodes of the second kind in squared energy and eight Legendre nodes in the direction cosine. For $I$ the angular denominator requires more nodes. The check uses at least 32, pairing opposite directions. On rows 1, 5 and 36 it increases both orders from 48 to 64, changing $I$ and $\Delta I$ by less than $2\times10^{-37}$ relatively at fixed distribution approximation. Over all 40 rows, relative discrepancies from the tables were below $3.5\times10^{-12}$ for the particle moments and $7.4\times10^{-13}$ for the geometric integral and its change. Numerical agreement at fixed approximation does not bound the error of that approximation.

The comparison tests integral formulas for the leading signal. It supplies no simulated detector sensitivity or full time evolution of the star.
