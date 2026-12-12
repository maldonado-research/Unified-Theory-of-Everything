# Two real amplitudes can retain energy from every donor angle

A [single continuous sign-equivariant amplitude](RELATED.md) vanishes at some angle. Two suffice to avoid this obstruction in the radiation model. Here are lower bounds for the fraction of the comoving incident energy stored coherently at the **donor cutoff**, with a common rule for all angles and one incident channel. The two rules require access to donor time $s$ and its rate $\sigma=ds/dt$ in wall proper time $t$. The second also uses the wall radius $a$.

| Wall coupling cap $F$ | Precomputed in donor time | Updated using the geometry |
|---:|---:|---:|
| 150 | > 0.9342 | > 0.8798 |
| 200 | > 0.9774 | > 0.9762 |
| 300 | > 0.9864 | > 0.9978 |
| 500 | > 0.9873 | > 0.99990 |

These are **sufficient guarantees**, so a smaller entry need not indicate worse performance. No receiver is tuned to the initial angle or to the sign of the incident amplitude. Neither bound pays for synchronization, sensing, control electronics or transfer into another field. A receiver restricted to a predetermined wall-time schedule has a different information budget, as in the [wall-time construction](GRAMIAN.md).

## Input and clock

Use the [two-mode donor](../wave_capture/NUMERICS.md) and a pure radiation wall throughout the launch. In the notation of [the readout test](RELATED.md), the donor state is $Z(s)c$ for the unit vector $c=(\cos\alpha,\sin\alpha)^T$. Write $S=4\pi/\omega$ and $q=-Z_v^T G$. With $J=a^2j$ in wall time the input per square root of donor time is

$$
Y=J/\sqrt{\sigma}=w q^T c,\qquad w=\sqrt{E_0 a\sigma},\qquad
\int_0^S Y^2\,ds=\int J^2\,dt .
$$

The [launch bounds](../drive/GEOMETRY.md) hold since the total pressure is one third of the density. Put $z=|Zc|^2$ and $D_R=\sqrt{1+R^2}$. The donor dissipation and the clock give

$$
-z'=(q^Tc)^2,\qquad
w^2=E_0(1+z)\kappa,\qquad
\kappa=\frac{D_R e^\lambda/2-E_0/R^2}{1+e+H}.
$$

Here primes denote donor time derivatives, $e$ is total wall energy density and $\lambda$ is the donor rapidity variable. The enclosure implies

$$
L=4.166<\kappa<U=4.428,\qquad \sigma<\sigma_*=1.885 .
$$

Define $M=\int_0^S qq^Tds$. For every unit $c$, $c^TMc=1-z(S)$. Since $z$ is nonincreasing and its integral is below $0.00102$ by the launch Lyapunov estimate, $M\succeq m I$ with $m=0.877$.

## A common two-coordinate rule

Use the [passive equations](CONTROL.md) with zero skew and dissipation terms, $X(0)=0$ and $X\in\mathbb R^2$. Use wall coupling $f=\sqrt\sigma\,g$, so in donor time $X'=2gY-g(g^TX)$ and the bath gains $(Y-g^TX)^2$ per unit donor time. The following forward form of the [Gramian construction](GRAMIAN.md) accommodates a changing geometry. For a template column $h$ and an invertible two-by-two matrix $V(0)$ set

$$
V'=\tfrac12 hh^T V^{-T},\qquad g=V^{-1}h/\sqrt2 .
$$

Direct differentiation gives

$$
P=VV^T=P_0+\int_0^s hh^Tdu,\qquad
V X=\sqrt2\int_0^s hY\,du,\qquad
|f|^2=\frac{\sigma}{2}h^TP^{-1}h .
$$

Positive $P_0$ keeps $V$ invertible, while the integral bounds its norm. Thus the construction is regular through first light. $P_0$ fixes the initial gain, with no initial energy in $X$. Both rules reverse $X$ under $c\mapsto-c$ because the geometry is unchanged.

## Precomputed donor-time rule

For $F>0$ take
$$
\eta=\frac{1}{1+(93.01/F)^6},\qquad h=q,\qquad P_0=\frac{1-\eta}{\eta}M.
$$
All of $g(s)$ can be computed in advance from the bare donor matrix. Only the conversion to $f(t)$ uses the arriving clock. Since $P(S)=M/\eta$, the stored fraction is exactly $\eta$ times the squared norm of the projection of $Y/\|Y\|$ onto the two functions in $q$ in $L^2(ds)$. Its squared overlap with the normalized $q^Tc$ gives a lower bound on this projection.

Set $b=q^Tc$ and consider the two successive changes of direction from $b$ to $\sqrt{1+z}\,b$ to $Y$. The first angle $\theta_1$ is computable since $b^2ds=-dz$. With $x=\sqrt{(1+z(S))/2}$,
$$
\cos^2\theta_1=
\frac{\left(\int_{z(S)}^1\sqrt{1+z}\,dz\right)^2}
{(1-z(S))\int_{z(S)}^1(1+z)\,dz}
=\frac{8(1+x+x^2)^2}{9(1+x)^2(1+x^2)} .
$$
The last expression is increasing on $[1/\sqrt2,1]$, giving $\cos\theta_1>0.995265$ and $\sin\theta_1<0.0972$. For the second angle, multiplication by a positive function in $[l,u]=[\sqrt L,\sqrt U]$ gives $\sin\theta_2\le(u-l)/(u+l)<0.01525$. Indeed, averaging against the normalized squared intermediate waveform, the multiplier $d$ obeys $\langle d^2\rangle\le(l+u)\langle d\rangle-lu$. This gives $\langle d\rangle^2/\langle d^2\rangle\ge4lu/(l+u)^2$. Hence $\cos\theta_2>0.99988$. The total angle is at most their sum, so the coherent fraction satisfies

$$
\boxed{\frac{|X(S)|^2}{2\int_0^S Y^2 ds}
\ \ge\ \eta\cos^2(\theta_1+\theta_2)>0.98736\,\eta .}
$$

## Rule updated with the geometry

Set
$$
\delta=m E_0 L (107.64/F)^6,\qquad h=wq,\qquad P_0=\delta I.
$$
The current $a,\sigma$ suffice for $w$. There is no use of future geometry. Now $Y=h^Tc$, so at the cutoff
$$
N=\int_0^S hh^T ds\succeq m E_0 L I,\qquad
V(S)X(S)=\sqrt2 Nc .
$$
Dividing stored by incident energy gives
$$
\boxed{\frac{c^T N(\delta I+N)^{-1}Nc}{c^T Nc}
\ \ge\ \frac{1}{1+(107.64/F)^6}.}
$$
Both donor coefficients are recoverable in the ideal equations as $c=N^{-1}V(S)X(S)/\sqrt2$, with $N=V(S)V(S)^T-\delta I$. This identity presumes exact state readout and model parameters.

## Why both wall couplings stay below the cap

For any unit vector $d$, put $r=|q^Td|$. The donor equation gives $(q^Td)'=G^T\Omega Z_X d-|G|^2 q^Td/2$ with $Z_X$ the position block. Thus $r'\le|\Omega G|<C=713000$ almost everywhere, since the donor state norm cannot exceed one. Starting from zero this yields

$$
\int_0^s r(u)^2du\ge\frac{r(s)^3}{3C}
$$
by integrating $(r^3)'\le3Cr^2$. Use $h^TP^{-1}h=\max_{|d|=1}(h^Td)^2/(d^TPd)$. For the precomputed case the directional quotient is at most $r^2/(A+r^3/(3C))$ with $A=m(1-\eta)/\eta$. The maximum over $r\ge0$ occurs at $r^3=6CA$. Consequently

$$
|f|^6\le B^6\frac{\eta}{1-\eta},\qquad B^6=\frac{\sigma_*^3 C^2}{6m}<93.01^6 .
$$

For the second rule put $D=U/L$. Since $z$ decreases, for $u\le s$ we have $w(u)^2\ge w(s)^2/D$. Also $w(s)^2\le 2 E_0 U$. Hence the quotient is at most
$$
\frac{w(s)^2 r^2}{\delta+w(s)^2 r^3/(3CD)}
\le D\frac{r^2}{\delta/(2 E_0 L)+r^3/(3C)} .
$$
The same maximization gives $|f|^6\le 2D^3 B^6 m E_0 L/\delta<F^6$ since $2D^3 B^6<107.64^6$. The rational [checker](check_two.py) verifies the constants and the rounded table conditional on [the launch enclosure](../drive/check_geometry.py). Bounds apply through the specified cutoff. They establish no release efficiency or cosmological outcome.

## Numerical check of release along the measured direction

The [simulation](simulate_two.py) also tests a specific transfer after capture at $F=300$. It reads the direction $n=X(S)/|X(S)|$ of the pair updated with the geometry. Only this direction couples to the scalar. The orthogonal component starts at zero and remains zero. Thus the [release equations](receiver.py) start with positive amplitude $|X(S)|/a^2$ and the computed bath fraction. The direction changes sign when both donor modes reverse. A fixed projection would have the [blind direction](RELATED.md) discussed earlier.

The rotation begins immediately at cutoff with angular rate $5000\sin^2(5000t)$ for $0\le t\le\pi/5000$ and zero thereafter. The scalar damping is 1 through the crest and rises linearly in field value to 8 across the shoulder, remaining 8 above it. The table gives the first crossing of $H$ from negative to positive, in dimensionless wall proper time since cutoff.

| Initial angle | Precomputed fraction | Geometry-updated fraction | Turn time | Turn radius |
|---|---:|---:|---:|---:|
| Center $\alpha_0$ | 0.99005481 | 0.99880022 | 3.125221 | 4.604998 |
| Offset $\alpha_1$ | 0.98983094 | 0.99880021 | 3.124976 | 4.605008 |
| $\alpha_0+\pi/2$ | 0.98970464 | 0.99880045 | 3.130684 | 4.604760 |
| Cubic onset $\arctan[-G_1/(4G_2)]$ | 0.99068741 | 0.99880024 | 3.125881 | 4.604969 |
| $\alpha_0+\pi$ | 0.99005481 | 0.99880022 | 3.125221 | 4.604998 |

Run `python -B simulate_two.py`. Two runs use maximum launch steps $S/128$ and $S/400$ and the two release resolutions. Each checks the coupling limit at solver evaluations, both matrix identities, energy including the independently integrated bath, reconstruction of the donor coefficients and a turn before $t=5.1$. The two runs agree within absolute tolerances $10^{-9}$ for stored fractions and amplitudes and $10^{-6}$ for turn time and radius. These are sample checks. The table alone cannot establish a turn at all angles or permanent expansion.

## Worst-case loss at large coupling

Consider the infimum over admissible receivers of the largest bath fraction over all donor angles. For the single incident channel of [CONTROL.md](CONTROL.md), with the above sensing permitted, this infimum scales as $\Theta(F^{-6})$. Indeed one fixed angle with a linear onset already gives a positive constant times $F^{-6}$ as a lower bound at large $F$, even under optimal signed control. The geometry-based pair gives a common rule whose worst loss is at most $(107.64/F)^6$. The pair is continuous and changes sign under reversal, so the same order holds under these symmetry requirements for two real amplitudes. The leading minimax coefficient remains unknown.
