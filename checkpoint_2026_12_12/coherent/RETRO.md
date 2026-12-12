# Applying the radius test to the earlier driven bath

The [earlier launch](../drive/RETURN.md) stored most of the pulse in a bath whose comoving energy could only increase. Consider changing its law **after** the pulse to allow release. How much bath energy must disappear before the contracting shell could stop? For that launch, the old acceleration comparison alone requires a loss above **90.44% for every donor angle**. Adding the energy and mass balances below gives a bound above **90.55%**. Both are necessary conditions. The loss measures depletion of the bath, regardless of destination.

## A fixed comparison even when the bath depletes

Let $S$ be comoving bath energy, $s=\inf S$ from cutoff through a proposed first zero of $H$, and $\ell=1-s/S_0$. Use the old stress coefficient $\kappa=4-3\sqrt{2}/32$. In addition to $a>0$, $\dot a=aH$, $\mu>0$ and $H<0$ before arrival, impose
$$
H^2=e(2+e)+\mu a^{-4}-a^{-2},\quad
\dot e=-3H(e+p)-L,\quad \dot\mu=2a^4(1+e-H)L,
$$
$$
L\ge0,\qquad e\ge S/a^4\ge0,\qquad 3(e+p)\ge\kappa S/a^4.
$$

Here $L$ denotes outgoing power density. The old fixed mass case has $L=0$. Assume a regular continuation without new incident power. Following [HDblast's radiation comparison](https://github.com/maldonado-research/HDblast/blob/6e7a7ef9b1f353a964423a36ce903fad0863358b/research/HDBLAST_HEAT_RESPONSE_20261212/theory.md), replace the radiation amount by a constant **effective floor** $Q=\kappa s/4$. This choice uses only the two stress bounds. It does not assume $\dot S\ge0$ or treat the driven bath as exact radiation.

Let $y=a^{-2}$, $W=e-Qy^2\ge0$, $N=e+p-4Qy^2/3\ge0$. At any fixed candidate $z\ge y$, put $Y=W+Qz^2$, $F(z)=Y(2+Y)+\mu z^2-z$. Then $\dot W=-3HN-L$ and, until that candidate is reached,
$$
\dot F(z)=2L[(a^4z^2-1)(1+W)-a^4z^2H]-6H(1+Y)N\ge0 .
$$

Since $F(y)=H^2$, finite arrival requires $\min_{z\ge y_0} F_0(z)<0$. At equality, a first zero would need the unique minimizer $z_*>y_0$ and $\dot F(z_*)=0$ throughout. This forces $L=N=0$ almost everywhere, hence constant $W,\mu$. The double root takes infinite time by integration of $1/(2z\sqrt{F_0(z)})$. The [new receiver test](GATE.md) uses a different fraction and an actual radiation coefficient of 4. To use its threshold function here, the corresponding mathematical fraction is $1-Q/(a_0^4e_0)$, distinct from $\ell$.

## Bounds for every angle

Translate the polynomial about the initial state,
$$
F_0(z)=H_0^2-(z-y_0)+[\mu_0+2(1+e_0)Q]\,(z^2-y_0^2)+Q^2(z^2-y_0^2)^2 .
$$
Dropping the final square gives a necessary quadratic test. Minimizing over $z\ge y_0$ yields
$$
[2\mu_0+(1+e_0)\kappa s]/a_0^2 < p_{\max}=1+x^2-x\sqrt{2+x^2},\qquad x=-a_0H_0.
$$
Indeed for the left side $p_c<1$ the minimizing point is $y_0/p_c$, and negativity requires $(1-p_c)^2>2p_c x^2$. For $p_c\ge1$ the minimum is $H_0^2$. The [old acceleration argument](../drive/RETURN.md) gives the same requirement with $1+e_0$ replaced by 1 under its original assumptions alone.

Write $b=1-2\mu_0/a_0^2$. If $b\le0$ a turn is excluded. Otherwise the earlier launch bounds give $b<0.168$, $x>v(b)=0.049+0.05b$, $\kappa S_0/a_0^2>0.808(1+b)$ and $e_0\ge (1+b)/(2a_0^2(2+e_0))>0.011$ using $a_0\le4.7$ and $e_0<0.016$. Since $p_{\max}$ decreases with $x$, both tests require
$$
A(1-\ell)<\frac{b+v(0.168)^2-1.414v(b)}{0.808(1+b)}\le0.095504 ,
$$
with $A=1$ or $A=1+e_0$, respectively. The affine numerator has positive slope and negative intercept so the upper bound follows at $b=0.168$.

## Numerical size of the correction

Across the [17 saved endpoints](../drive/DRIVE.json), the smallest and largest critical losses are approximately

| Comparison | Smallest | Largest |
|---|---:|---:|
| Earlier acceleration bound | 0.94268855 | 0.94269620 |
| Quadratic with $1+e_0$ | 0.94342479 | 0.94343233 |
| Full quartic | 0.94342868 | 0.94343621 |

Most of the change comes from $1+e_0$. The [checker](check_retro.py) treats the recorded decimals $a_0,H_0,\mu_0,S_0$ as exact and takes $1+e_0=\sqrt{1+H_0^2+y_0-\mu_0y_0^2}$. At fixed $z>y_0$, $F_0$ increases with $Q$. For each trial loss the code bounds both square roots by rationals. A witness with negative upper polynomial proves a negative minimum. For a positive sign it uses $F_0''\ge2\mu_0$ to bound the lower polynomial everywhere by its value at the witness minus its slope squared divided by $4\mu_0$. Each critical loss is bracketed to width below $10^{-10}$. These intervals concern the decimal inputs only. They exclude neither integration error in the launch nor other outcomes under different stress or flux laws.
