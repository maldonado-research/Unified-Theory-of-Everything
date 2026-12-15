# Can local wave returns identify the donor?

In the assumed five-dimensional dust model, ideal local kernel data at a single event determine the radius, proper expansion rate, dust rest mass parameter and exterior mass parameter. Two angular degrees of the **tensor** sector suffice. The scalar returns then provide separate tests. The inversion can be very sensitive to small errors.

This is an inverse problem **at the donor**. It assumes a quiet interior, identified ingoing and returning master derivatives, the $\sqrt R$ normalization of [the kernel calculation](SYMBOL.md), the donor proper clock and known units with AdS length one. It does not reconstruct the local kernel from signals measured at the receiver. Unknown propagation, source, clock and gain would require additional information.

## Reconstruction without subtracting a reference vacuum

Prescribe the exterior incoming derivative and measure the exterior outgoing derivative at the dust. Let $K_{\rm raw}(\tau,s)$ be this causal reflection kernel with the actual quiet interior included. Use
$$
 K_0=K_{\rm raw}(s,s),\qquad T_\ell=\partial_1 K_{\rm raw}^{\rm tensor}(s,s).
$$
The derivative holds emission time fixed. For example a unit step started at $s$ produces $K_0\Delta+(T_\ell+\dot K_0)\Delta^2/2+O(\Delta^3)$ at $s+\Delta$, where $\dot K_0$ differentiates along the diagonal. One step alone measures the sum in the second term. The formulas below use the kernel derivatives themselves.

The common leading coefficient is $K_0=3d/4$ with $d=2m/R^3$. In the tensor sector the shell part of the slope is $9d^2/16-15Hd/8$. The pure AdS interior adds $-\mathcal V_i/(4f_i)$, with $f_i=1+R^2$. Thus for $L_\ell=\ell(\ell+2)$,
$$
 T_\ell=\frac{9d^2-30Hd-15}{16}-\frac{L_\ell+3/4}{4R^2}.
$$
In particular three tensor slopes must be collinear as functions of $L_\ell$, with negative slope. Given two distinct degrees $j,k\ge2$, set
$$
 d=\frac43 K_0,\qquad u=-4\frac{T_k-T_j}{L_k-L_j},\qquad
 Z=T_j+\frac{(L_j+3/4)u}{4}.
$$
We recover
$$
\begin{aligned}
 R&=u^{-1/2},\qquad H=\frac{9d^2-15-16Z}{30d},\qquad m=\frac12dR^3,\\
 \beta_i&=\sqrt{1+u+H^2},\qquad \beta_o=\beta_i-d,\qquad
 \mu=R^4 d(2\beta_o+d).
\end{aligned}
$$
These use the positive interior root and the [background jump](DONOR.md). Require $d,u>0$, $H<0$ and $\beta_o>|H|$ for the collapsing static-exterior branch. If nearby event data exist, test $\dot K_0=-3HK_0$ and constant $m,\mu$. No independently specified exterior potential enters the tensor reconstruction.

A constant common rescaling of the incident and returned amplitudes cancels. A varying one matters. For example omitting $\sqrt R$ on both derivative signals changes $T_\ell$ to $T_\ell-HK_0/2$. For those unscaled proper derivatives the same inversion works using **$36d$** in place of $30d$ in the denominator for $H$. Different gains on the incoming and returned waves can even change $K_0$.

## Angular test with scalar waves

For each sector convert the raw slope to the vacuum-subtracted slope by adding its respective exterior $\mathcal V_o/(4 f_o)$, evaluated with the recovered parameters. Write $K_1^S,K_1^T$ for the resulting scalar and tensor slopes. With $x=\mu/R^2$ and $\nu_\ell=L_\ell-3$ the [predicted difference](SYMBOL.md) implies
$$
 D_\ell=\frac{K_1^S-K_1^T}{3d},\qquad
 \boxed{\frac1{D_\ell}=\frac1{\beta_o}+\frac{6x}{\beta_o}\frac1{\nu_\ell}} .
$$
Three or more degrees can test the line, and even one can test a prediction from the tensor reconstruction. A common time-dependent rescaling applied identically to both sectors cancels from the slope difference since their leading terms agree.

If the subtracted slopes are supplied independently, two scalar degrees give an alternative. The intercept determines $\beta_o$, the slope divided by six times the intercept gives $x$, and $R^2=x/[d(2\beta_o+d)]$. The tensor slope gives $H=(9\beta_o d+9d^2-8K_1^T)/(15d)$, with $\beta_o^2-H^2=1+(1-x)/R^2$ as a check. Subtracting a vacuum calculated from the very parameters being fitted would compromise that independence.

## Numerical sensitivity

For an illustrative collapsing event take $m=0.4890575$, $\mu=9.395$, $R=4.69$ and the negative root for $H$. These are model inputs. For each recovered quantity $p$ the table gives the local condition number $\sum_{z\in\{K_0,T_j,T_k\}}|(z/p)\,\partial p/\partial z|$. It bounds the first-order relative error divided by the maximum independent relative error in the three normalized inputs.

| Degrees | Radius | Expansion rate | Dust mass | Exterior mass |
|---|---:|---:|---:|---:|
| 2 and 20 | 0.711 | 584 | 3.13 | 8.63 |
| 20 and 21 | 12.7 | 65,874 | 39.0 | 755 |

Nearby high degrees give an especially sensitive intercept. Even for the wider pair, recovering $H$ involves subtracting large terms and dividing by a small density. The numbers exclude errors in estimating a kernel from a finite pulse. The [checker](check_inversion.py) tests the identities, reconstructs the example and differentiates the inverse map.
