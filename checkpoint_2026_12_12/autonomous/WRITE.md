# Smooth local capture from an empty receiver

During the [radiation launch](../coherent/ANGLES.md), let $j$ be the local signed input amplitude and $x$ a real stored amplitude. Let $\rho$ receive the unmatched input and $D$ receive dissipation from storage at rate $\lambda=0.01$. Use the local density $e=x^2/2+\rho+D$ and pressure $e/3$. Begin with $x=\rho=D=0$. Choose a constant coupling limit $F>0$ and smooth local response

$$
f=\frac{j}{[x^{32}+\delta^{32}+(j/F)^{32}]^{1/32}},\qquad \delta=10^{-4},
$$

$$
\dot x=2fj-f^2x-2Hx-\lambda x,\qquad \dot\rho=(j-fx)^2-4H\rho,\qquad \dot D=\lambda x^2-4HD .
$$

Here $\delta$ has the units of $x$ in the model. Even at vacuum $f$ is smooth with $|f|<F$. For numerical work one can factor the maximum of $|x|,\delta,|j|/F$ out of the denominator before taking powers. The order 32 approximates a maximum while retaining smoothness. The response uses just the instantaneous $x$ and $j$. In particular it needs neither the donor clock nor a differentiated signal.

| Coupling limit | Guaranteed fraction in the store at cutoff for every donor angle |
|---:|---:|
| $F\ge200$ | $>99.37\%$ |
| $F\ge220$ | $>99.55\%$ |

Both exceed the [99.36% loading prerequisite for the earlier staged release](../coherent/TURN.md). Any change to the subsequent release requires its own analysis. The bounds assume the stated deterministic instantaneous response, with no cost for sensing or tuning and no noise or delay.

The law **rectifies the input**. Reversing $j$ reverses $f$ and leaves $x$, $\rho$ and $D$ unchanged. This deliberately drops the sign-equivariance assumption behind the [one-coordinate obstruction](../coherent/RELATED.md). The stored amplitude does not retain the incident sign. At $x=0$, $\dot x=2fj\ge0$, so $x$ remains nonnegative. Energy balance gives $\dot e=j^2-4He$. Thus the same radiation geometry applies and the local equations remain regular throughout the bounded pulse.

## Comparison with the best capped response

Set $X=a^2 x$, $J=a^2j$, $b=|J|$, $S=a^4(\rho+D)$ and $E=a^4e=X^2/2+S$. In these coordinates $\dot E=b^2$ and
$$
\dot X=2b|f|-X|f|^2-\lambda X,\qquad
|f|=\frac{b}{[X^{32}+(a^2\delta)^{32}+(b/F)^{32}]^{1/32}} .
$$
Write $U=X+\Delta$ with the constant $\Delta=4.7^2\delta=0.002209$. Since $a\le4.7$, we have
$$
q_0=\frac{b}{[U^{32}+(b/F)^{32}]^{1/32}}\le |f|,\qquad X|f|\le b.
$$
The quadratic in $|f|$ giving $\dot X$ increases up to $X|f|=b$, so $\dot U+\lambda U\ge 2bq_0-Uq_0^2$.

Choose any $0<c\le0.96F$. Let $g_c(b,U)=\max_{0\le q\le c}(2bq-Uq^2)$, the [optimal scalar rate](../coherent/CONTROL.md). For $b>0$ write $w=cU/b$ and $p=Uq_0/b=w/[w^{32}+(c/F)^{32}]^{1/32}$. If $w\le0.99$, then $p\ge w$ since $0.99^{32}+0.96^{32}<1$. Thus $q_0$ achieves at least the capped rate in this case. If $w\ge0.99$, monotonicity in $w$ gives $0.99\le p\le1$, so
$$
2bq_0-Uq_0^2=\frac{b^2}{U}[1-(1-p)^2]\ge0.9999\, g_c(b,U).
$$
The same inequality holds at $b=0$. Compare to the undamped optimum $\dot u=g_c(b,u)$ from zero. Write $Z=0.9999\exp(-\lambda t)u$. Since $0\le Z\le u$ and $g_c$ is nonincreasing in its second argument,
$$
\dot Z+\lambda Z=0.9999\exp(-\lambda t)g_c(b,u)\le0.9999g_c(b,Z),\qquad
\dot U+\lambda U\ge0.9999g_c(b,U).
$$
Therefore $U\ge Z$ throughout the pulse.

Let $S_c$ denote the undamped optimal receiver's loss at cutoff. With all energies evaluated there, $T<0.00882$ and $E>6.344$ from the launch enclosure,
$$
\boxed{\sqrt{\eta}=\frac{X}{\sqrt{2E}}\ge0.9999(1-\lambda T)\sqrt{1-S_c/E}-\frac{\Delta}{\sqrt{2E}} .}
$$
For $F\ge220$, the earlier linear rise estimate $S_c\le0.079258(5.6\times10^6)^2/c^6$ already gives $\eta>99.39\%$ at $c=211.2$. Accounting for donor damping sharpens this result.

## Bounding the rise with donor damping

Retain the notation of the [donor calculation](../coherent/CONTROL.md) with donor proper time $s$, $\sigma=ds/dt<1.91$, $J=Cq$, $0<C<4.09$, $\dot C/C<2.8$. Set $k=|G|^2/2$. For $r=|q|$ we have $r(0)=0$ and
$$
\frac{dr}{ds}\le713000-kr .
$$
Thus $kr\le713000$. This nonnegative upper bound on the derivative allows the replacement of $\sigma$ by 1.91 in
$$
\dot b\le 2.8b+C\sigma(713000-kr)
\le 2.8b+1.91(4.09\cdot713000-kb)\le L-Kb,
$$
where $L=5600000$, $K=17200$. The derivative inequalities hold almost everywhere, including for a pulse that changes sign.

Consider the rising input $B(t)=P(1-e^{-Kt})$, $P=L/K$. For the optimal receiver at cap $c$, write $v$ for its response to $B$. As in the [linear ramp proof](../coherent/CONTROL.md), this is the worst permitted rise for total loss. Indeed $b(t)\le B(t)$ and integration backward from $t$ gives $b(t-h)\ge B(B^{-1}(b(t))-h)$ for $0\le h\le B^{-1}(b(t))$. By monotonicity of the rate in the input,
$$
u(t)\ge v(B^{-1}(b(t))),\qquad b(t)\le B(v^{-1}(u(t))).
$$
The strictly increasing $v$ is unbounded because $B$ tends to a positive constant. The optimal loss per unit amplitude gained is zero when $b\le cu$ and otherwise equals $(b-cu)^2/[c(2b-cu)]$, increasing in $b$. Integrating in $u$ bounds $S_c$ by the total optimal loss for $B$.

## Two finite witnesses for the rising input

Use $z=c^2 t$, $d=K/c^2$ and $y=e^{-dz}$. A receiver held at constant cap $c$ on this positive input has
$$
cv_{\rm cap}/P=2\left[1-e^{-z}-\frac{y-e^{-z}}{1-d}\right].
$$
The [rational checker](check_write.py) verifies at the two points below that $cv_{\rm cap}/P>1-y$ and $1-y>dy$. The optimal amplitude is at least $v_{\rm cap}$ there. Matching then persists because at equality $cv=B$ the derivative of $cv-B$ is $c^2B-\dot B>0$, a condition preserved as $B$ rises and $\dot B$ falls.

At each witness subtract the lower bound $B^2/(2c^2)$ on stored energy from the incident integral. This bounds all the loss, including for a pulse ending earlier.
$$
S_c\le\left(\frac{P}{c}\right)^2\left[z-\frac{2(1-y)}{d}+\frac{1-y^2}{2d}-\frac{(1-y)^2}{2}\right].
$$

| Comparison cap $c$ | Witness $z$ | Upper bound on $S_c$ |
|---:|---:|---:|
| 192 | 1.398 | 0.02952 |
| 211.2 | 1.425 | 0.01797 |

The checker encloses the exponentials with Taylor polynomials and geometric remainders, then applies the boxed comparison. No pulse samples enter these bounds. The cap values give sufficient guarantees and carry no claim of minimality.
