# How large is the maximum radius?

Continue the [staged law](TURN.md) without changing the potential, dissipation or bulk mass. Let $s$ denote dimensionless wall time since the first turn, $a_b$ the radius there, $N(s)=\log[a(s)/a_b]$ and $s_m$ the first subsequent zero of $H$. Combining the [expansion](EXPANSION.md) and [return](LATE.md) arguments gives stricter limits.

$$
\boxed{N(18000)>495,\qquad 980<N(s_m)<1112,\qquad
\exp(849)<s_m<\exp(1113).}
$$

The first 18,000 units have accelerated expansion by the earlier proof. The larger count to the maximum also includes later evolution. The large separation of time scales follows within this homogeneous effective system. No conversion to observed time or measured cosmological expansion has been established.

## Growth while the scalar supplies potential energy

Write $D=\phi_*-\phi$, $u=\dot\phi$, $r=u/D$ and $m^2=0.0025$. We use $D(0)>3.17$ and $r\le m^2/7.99+0.01\exp(-7.99s)$ from the expansion proof. Since $m^2/7.99<\beta=0.000313$, integration gives
$$
\sqrt{V(s)}=\sqrt{m^2/2}\,D(0)\exp\left(-\int_0^s r\,dv\right)
>0.1119\exp(-\beta s) .
$$

By $s=36$ the shell has passed $a=10$, and $a\sqrt V$ increases through $s=18000$. From $36$ to $60$, $H\ge\sqrt V>0.1$, so $N(60)>2.4$ and $a(60)>10\exp(2.4)>100$. Thus $a\sqrt V>10$ from $60$ to $18000$. The constraint now yields
$$
H^2\ge 2V-a^{-2}>1.99V,\qquad H>1.41\sqrt V .
$$

Leave one unit at the end to bound radiation production. Since $\exp(17999\beta)>279$,
$$
N(17999)>2.4+\frac{1.41(0.1119)}{\beta}
\left(1-60\beta-\frac{1}{279}\right)>495 .
$$

## Radiation during one unit forces further expansion

Let $R=\rho+x^2/2$ as in the return proof. With the rotation off and damping fixed at 8, $\mathcal R=a^4 R$ obeys $\dot{\mathcal R}=8a^4u^2$. It cannot decrease before the maximum. Over $17999\le s\le18000$ the expansion proof gives $\sqrt V>0.00037$, hence $D>0.01$. The return proof gives $r>\lambda=0.00029$. Integrating for this one unit alone,
$$
\mathcal R(s_m)>8(0.01\lambda)^2 a(17999)^4 .
$$

At $H=0$, the constraint and $e\ge R$ imply $a(s_m)^2\ge2\mathcal R(s_m)$. It follows that
$$
\frac{a(s_m)}{a_b}>4(0.01\lambda)a_b\exp[2N(17999)]>\exp(980),
$$
using $a_b>4.56$ and $4(0.01\lambda)(4.56)>\exp(-10)$. Even one unit of retained heat at large radius gives a strong lower limit on the eventual maximum. This step depends directly on retaining the radiation.

## A minimum time to reach that radius

The return proof gives $y=a^2$, $y(1)<35$ and $\dot y<24\exp(B)$ for $1\le s\le s_m$, with $B=0.322/\lambda$. Hence
$$
s_m-1>\frac{4.56^2\exp(1960)-35}{24\exp(B)}>\exp(849) .
$$

The upper limits on $N(s_m)$ and $s_m$ are those proved in [LATE.md](LATE.md). The [checker](check_bounds.py) verifies the additional constants with rational arithmetic and lower Taylor sums. No integration of a trajectory out to these times is required.
