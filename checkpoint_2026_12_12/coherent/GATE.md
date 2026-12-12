# How much coherent energy would permit a turn?

**A sufficiently large captured fraction is necessary. For a specified material it need not be sufficient.** We first allow the most favorable pressure history consistent with a fixed radiation floor and a null energy condition on the remainder. We then ask how much room this leaves for nonideal conversion or delay.

The [HDblast delayed-heat study](https://doi.org/10.5281/zenodo.25130128) already gives the [convex polynomial and exclusion at a nonnegative minimum](https://github.com/maldonado-research/HDblast/blob/38ae4beadfb63a3b85223bc33889ed2913318cf6/research/HDBLAST_HEAT_RESPONSE_20261212/theory.md), including an extension to energy escaping to the bulk. Here we specialize to zero bulk exchange after the pulse, invert the test for a **required capture fraction**, and derive a **budget for the work done during contraction** and a deadline if conversion is delayed. The [previous shell comparison](../drive/RETURN.md) used a weaker acceleration inequality for a hypothetical change after a different launch. Its percentage bounds do not transfer to the new receiver.

## State and stress assumptions

At the cutoff take radius $a_0>0$, expansion rate $H_0<0$, total energy density $e_0>0$ above the tension and constant bulk mass parameter $\mu>0$. Write $y=a_0^{-2}$, $z=a^{-2}$ and $E=e_0/y^2$. Let $\eta$ be the fraction of $E$ accessible for conversion. The residual radiation has comoving energy $S=(1-\eta)E$. We assume a regular homogeneous continuation with total pressure $p$ and

$$
H^2=e(2+e)+\mu z^2-z,\qquad
\dot H=z-2\mu z^2-3(1+e)(e+p),\qquad
\dot e=-3H(e+p),\qquad N=e+p-\tfrac43 S z^2\ge0 .
$$

The term $4S z^2/3$ is the enthalpy density of separately retained radiation. The bound holds if the rest obeys the null energy condition, even if some more radiation is produced. It would have to be reconsidered for radiation reabsorption, changed pressure bounds, new incident power or a different junction law.

Until a first turn, $\dot z=-2Hz>0$. Integrating the energy equation gives

$$
e=e_0+S(z^2-y^2)+D,\qquad
D(t)=\int_0^t(-3H)N\,dt'
=\tfrac32\int_y^z N(s)\frac{ds}{s}\ge0 .
$$

Here $D$ is nondecreasing. Define $Y=e_0+S(z^2-y^2)$ and $P_S(z)=Y(2+Y)+\mu z^2-z$. Then $H^2\ge P_S(z)$ for all $z\ge y$ reached while contracting. This lower bound is attained by retaining radiation $S z^2$ and taking the remainder to have constant density $\eta e_0$ and pressure $-\eta e_0$. Adopting that stress right at cutoff is an ideal limiting assumption. It supplies no dynamics for transforming an excited receiver into a vacuum component.

## Exact boundary in the ideal class

We have $P_S(y)=H_0^2>0$ and $P_S''=2\mu+4S(1+Y)+8S^2z^2>0$. A positive minimum on $z\ge y$ precludes a turn. A zero minimum also precludes a finite first turn. A zero of $H$ would then require $D=0$ through arrival at the unique double root. The integral of $1/(2z\sqrt{P_S(z)})$ diverges there. If the minimum is negative, the first root $z_b>y$ is simple and the ideal continuation reaches it in finite time, with $\dot H=-z_bP'_S(z_b)>0$. Thus a negative minimum is **necessary and sufficient for some continuation in the stated class** when arbitrary pressure matching at cutoff is allowed.

Even perfect capture cannot work if $y\ge1/(2\mu)$ or $e_0(2+e_0)\ge1/(4\mu)$. These tests come from $S=0$. Otherwise there is exactly one critical $S_*$ between 0 and $E$. Indeed $S=E$ gives pure radiation with $zP'_E-P_E=(\mu+2E)z^2+3E^2z^4>0$, so the minimum is positive. The minimum depends continuously on $S$, and $\partial_S P_S=2(1+Y)(z^2-y^2)>0$ for $z>y$. Any zero minimum is interior, which rules out two critical values. A turn requires

$$
\boxed{\eta>\eta_* = 1-S_*/E.}
$$

The threshold is strict. Equality corresponds to infinite approach time in the ideal case.

## Inverting the radius test and measuring the remaining budget

The density required for a turn is $g(z)=\sqrt{1+z-\mu z^2}-1$. Only the increasing part of $g$ is needed for the maximum, since $S\ge0$. In the regime where perfect capture is allowed,

$$
S_*=\max_{y<z\le 1/(2\mu)}\frac{g(z)-e_0}{z^2-y^2},\qquad
M(S)=\max_{y\le z\le1/(2\mu)}\{g(z)-e_0-S(z^2-y^2)\}.
$$

The first formula follows by asking for $P_S<0$ at some future radius. The second gives a density budget, with $M(S)>0$ equivalent to passing the ideal test. The maximizing radius parameter $z_c$ is either $y$ or the unique interior or right endpoint solution of

$$
1-2\mu z_c=4S z_c\sqrt{1+z_c-\mu z_c^2}.
$$

The left side decreases and the right side is nondecreasing on this interval. Every finite first turn obeys the strict inequalities
$$
z_b<z_c,\qquad D(t_b)<M(S).
$$
Indeed a turn requires $D(t_b)\le M(S)$ by the constraint. Reaching $z_c$ any earlier would require $D>M(S)$ there to keep $H^2>0$, contradicting monotonicity. For a turn at $z_c$ itself we would have $D(t_b)=M(S)$. On approach $D\le M(S)$ gives
$$
H^2\le [Y+M(S)][2+Y+M(S)]+\mu z^2-z.
$$
The right side has a double root at $z_c$ by the maximizing condition. Thus $|H|$ goes to zero at least as fast as $z_c-z$, and $\int dz/(2z|H|)$ diverges. This also excludes equality in the work budget, which would require the unique maximizer.

For example, kinetic energy of a canonical scalar contributes its squared proper-time velocity to $N$ when the other nonradiation contributions are nonnegative. Even a successful capture may leave little room for this work.

## A stronger requirement if the field must climb a barrier

Assume that the energy above the radiation floor includes a nonnegative scalar potential and other nonnegative pieces. Suppose the scalar reaches height $V_b$ before or at its first possible turn. Since $e-Sz^2=\eta e_0+D$ cannot decrease during contraction,

$$
\boxed{\eta e_0+M(S)> V_b .}
$$

Strictness follows from the finite-time work bound even if reaching the height coincides with the first zero of $H$.

Equivalently one must also have

$$
S<S_b=\max_{y\le z\le 1/(2\mu)}\frac{g(z)-V_b}{z^2}.
$$

The stronger lower limit on the coherent fraction is $\eta_b=\max(\eta_*,1-S_b/E)$ when the height is possible. If $S_b\le0$ the barrier followed by a turn is excluded even with perfect capture. The inequality is necessary, with no claim that a scalar with a prescribed potential can attain the limiting pressure history. A turn **before** the field reaches the barrier is outside this additional test. The original ideal test still applies.

## A deadline while all energy still behaves as radiation

Suppose the coherent fraction is held without loss and the **total** pressure remains $e/3$ up to an attempted conversion at $z=w$. Then $e=Ew^2$ and $D=(E-S)(w^2-y^2)$. For $\eta>\eta_*$ the exclusive upper limit is

$$
\boxed{w<w_*=\sqrt{y^2+\frac{M(S)}{E-S}}.}
$$

To see that the boundary is sharp, note that pure radiation has $P_E>0$ for every $z\ge y$. In particular $g(z_c)<Ez_c^2$ and thus $w_*<z_c$. For $w<w_*$ the favorable continuation starting at $w$ still has a negative polynomial at $z_c$, which is ahead of the shell. At $w=w_*$ it only reaches tangency. Waiting any longer excludes a turn in this class.

The corresponding proper-time limit is $\int_y^{w_*} dz/(2z\sqrt{P_E(z)})$. Once a receiver begins changing pressure during the wait, use $D$ and the remaining radii instead of this pure-radiation deadline. The deadline is not a universal limit on the duration of a gradual conversion.

## A fixed decimal check

Take $a_0=4.69951$, $\mu=9.396$, $e_0=0.013013$ as exact decimal values and use the negative constraint root for $H_0$. This is a reference calculation, separate from any fitted pulse. The [checker](check_gate.py) verifies

$$
0.94517073<\eta_*<0.94517074.
$$

With the [scalar potential](../wave_capture/simulate.py) reaching $V_b=0.01272$ at $\phi=0.0012$, the corresponding limit for a climb before the turn is

$$
0.97130903<\eta_b<0.97130904 .
$$

The second pair of brackets uses the same convex polynomial with $Y=V_b+S z^2$. The difference between the two limits quantifies the cost of requiring this particular barrier height.

| Accessible fraction | Density budget $M$ (approximate) | Exclusive deadline $w_*$ between |
|---|---:|---|
| 95% | 0.00001273 | 0.04530209179 and 0.04530209180 |
| 100% | 0.00020320 | 0.04563094060 and 0.04563094061 |

At each lower or upper bracket the script checks either a negative witness or a strictly positive global lower bound $P(z)-P'(z)^2/(4\mu)$ from $P''\ge2\mu$. These bracket checks use rational arithmetic. The callable numerical routines allow an absolute junction residual up to $10^{-10}$ and anchor the polynomial at the supplied $H_0^2$, shifting its constant by that residual. They use bisection and do not give rigorous enclosures for simulated inputs. Both threshold routines return 1 when no fraction can pass their respective tests. Both tests require exceeding the returned fraction strictly when the barrier is required by the first turn. The deadline routine returns $y$ when even immediate conversion cannot pass.
