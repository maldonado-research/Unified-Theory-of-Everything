# Recovering the dust from five scalar responses

**Five exact scalar slopes at a single donor event determine the local geometry, even with an unknown positive common gain and an unknown common offset.** This is a conditional identifiability result within the specified dust model. The inverse can magnify errors by orders of magnitude. A sixth slope gives a test of the model.

## Data required

Use the quiet interior and proper derivative convention of [the reflection calculation](SYMBOL.md). Let $S_\ell$ be the first observation-time derivative of the **raw** exterior scalar return kernel at coincidence, holding the input time fixed. Suppose we have five distinct integer degrees $\ell\ge2$ with
$$
 y_\ell=A S_\ell+B,\qquad A>0.
$$
The two nuisance parameters must be common to all degrees. For example the second derivative of the response to a unit step gives $S_\ell+\dot K_0$, whose extra term is common. No exterior vacuum subtraction, tensor mode or independent measurement of $K_0$ is required. The [two-degree tensor method](INVERSION.md) uses different data and is considerably better conditioned in the example.

This is an ideal local experiment at the moving donor. Receiver measurements after propagation and feedback need their own inverse calculation. Unknown degree-dependent gains, incident waves in the interior, pressure, or an unknown bulk law can invalidate the reconstruction.

## The rational dependence on angle

Write $m=\ell(\ell+2)-3$, $u=1/R^2$, $x=\mu/R^2$, $d=2m_d/R^3$ and $H=\dot R/R$. Here $m_d$ is the conserved dust parameter. Work in AdS length units and assume a positive mass shell on the collapsing branch in the static region. Undo the vacuum subtraction in the scalar slope of [the kernel calculation](SYMBOL.md) by subtracting $\mathcal V_o/(4f_o)$. Use $2d\beta_o=xu-d^2$. Direct division in $m$ gives
$$
 S(m)=-\frac u4 m+C+\frac{J}{m+6x}+\frac{D}{(m+6x)^2},
$$
$$
\begin{aligned}
16C&=1-15d^2-30Hd-15u+72ux,\\
J&=3x(3d^2-13ux+6u+2),\\
D&=72x^2(ux-u-1)=-72x^2u f_o<0 .
\end{aligned}
$$
The strictly negative double-pole coefficient makes it possible to select a unique root. The pole lies at a negative value of the angular variable and does not represent a physical resonance.

## Recovering the unknown pole

For the five values $m_i$ put $w_i=\prod_{j\ne i}(m_i-m_j)$. Form the quadratic or lower-degree polynomial
$$
 F(t)=\sum_{i=1}^5\frac{y_i(m_i+t)^2}{w_i}.
$$
At $t_*=6x$ the numerator being interpolated is cubic. Thus its fourth divided difference vanishes. Differentiating the trial polynomial, all terms of degree at most three in $m$ drop out again, except for the simple fraction from the double pole. Partial fractions of $1/\prod_i(z-m_i)$ evaluated at $z=-t_*$ give
$$
 F(t_*)=0,\qquad F'(t_*)=\frac{2A D}{\prod_i(m_i+t_*)}<0 .
$$
A quadratic has at most one root with negative derivative. This also covers the linear case. Reject data with no such positive root. With a sixth point one can recompute the root after changing one degree, or predict the extra slope directly.

## Recovering physical parameters

Interpolate $P(q_i)=y_i q_i^2$ at $q_i=m_i+t_*$. Four points suffice to determine the cubic. The fifth tests interpolation at the chosen root but is already used in finding that root. If $L$ is its cubic coefficient, $P(0)=AD$, $P'(0)=AJ$ and $L=-Au/4$. Therefore
$$
\begin{aligned}
 x&=t_*/6,& f_o&=\frac{P(0)}{288x^2 L},& R^2&=f_o+x-1,& A&=-4R^2 L,\\
 d^2&=\frac13\left[\frac{P'(0)}{3Ax}+13ux-6u-2\right],&
 \beta_i&=\frac{xu+d^2}{2d},& H&=-\sqrt{\beta_i^2-1-u}.
\end{aligned}
$$
Require $L<0$, $P(0)<0$, $f_o,R^2,d^2>0$, take $d>0$ and check $\beta_i-d>|H|$ and $H<0$. Then $m_d=d R^3/2$, $\mu=x R^2$. The additive offset can be found from any one reading. With an unknown offset, the sign of $H$ comes from the stipulated collapse. It cannot be distinguished from expansion by these data alone.

## Sensitivity and the choice of degrees

Use the same illustrative event as the [tensor example](INVERSION.md), with $R=4.69$, $m_d=0.4890575$ and $\mu=9.395$. Define the local condition number of a quantity $p$ by $\sum_i s_i|\partial p/\partial y_i|/|p|$. For small independent errors bounded by $\epsilon s_i$, the worst relative error at first order is this number times $\epsilon$. Consider two error models.

- Relative errors use $s_i=|y_i|$ at $A=1,B=0$.
- Errors relative to the span use $s_i=\max y-\min y$ for all five. This condition number is unchanged by positive common affine recalibration.

The [numerical scan](check_five.py) evaluated all 1,533,939 five-degree subsets of degrees 2 through 48. The table lists the best sets found for each quantity separately. These finite precision rankings apply only at the stated event.

| Quantity | Relative errors, best degrees | Condition number | Span errors, best degrees | Condition number |
|---|---|---:|---|---:|
| $x$ | 2, 3, 4, 6, 48 | 99.4 | 2, 3, 4, 6, 8 | 967 |
| $R$ | 2, 3, 4, 6, 48 | 64.5 | 2, 3, 4, 6, 8 | 616 |
| $d$ | 2, 3, 4, 6, 48 | 319,754 | 2, 3, 4, 6, 8 | 3,115,147 |
| $m_d$ | 2, 3, 4, 6, 48 | 319,560 | 2, 3, 4, 6, 8 | 3,113,299 |
| $\mu$ | 2, 3, 4, 6, 48 | 29.6 | 2, 3, 4, 5, 6 | 203 |

To differentiate without solving a poorly scaled system at every subset, hold $m$ fixed and expand the variation in $q=m+t_*$. Then $q^3\delta y$ is a quartic with coefficients, in descending order,
$$
 \delta L,\quad \delta(AC+B)-t_*\delta L,\quad
 \delta(AJ),\quad \delta(AD)-AJ\,\delta t_*,\quad -2AD\,\delta t_* .
$$
Lagrange interpolation gives the five variations from unit errors at individual nodes. Differentiate the explicit formulas above. The checker verifies the partial fractions, reconstructs the input exactly with two calibrations and compares the derivative to the forward Jacobian. The large mass sensitivity arises when extracting a small $d^2$ by cancellation. There is no finite-noise guarantee. Redundant degrees and a direct fit to the waveforms would be important in any practical test.
