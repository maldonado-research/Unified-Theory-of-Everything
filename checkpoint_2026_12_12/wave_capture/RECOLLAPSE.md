# Finite expansion time when the interaction vanishes at the minimum

The closed wall must enter contraction in finite proper time if the interaction is anchored at the minimum of the well and the wall reaches the low-energy region below. The proof gives an upper bound on the remaining expansion time even when curvature is extremely small. It does not follow the subsequent contraction or imply a singularity.

## The change to the model

Use the [adjusted interaction](WALL.md) after illumination and after the switch to the constant plateau, with no incoming bath wave, fixed $\mu\ge0$, $\gamma=1$ and the same $b,V,m=0.05,\phi_*$. On this plateau the equations take the form of the [base system](BASIN.md) with the shifted primitive

$$
\beta(\phi)=\int_{\phi_*}^{\phi} b(s)\,ds=B(\phi)-B_* .
$$

Let $d$ be the bath boundary variable for this choice, so $C=(\beta+d)/2$ and $\dot d=-3Hd$. This changes the physical coupling in a varying volume. Simply subtracting $B_*$ from an already evolved solution for $D$ would give $\dot d=-3H(d+B_*)$, a different equation. Bath initial data must also be specified for the changed model.

Write $x=\phi-\phi_*$, $z=mx$, $u=\dot x$, $E=(u^2+z^2)/2$, $V=z^2/2$, $e=E+r$, $H=\dot a/a$ and $y=a^{-2}$. In the quadratic well the equations are

$$
\begin{aligned}
\dot u&=-(1+3H+b^2)u-mz-3Hbd,\qquad \dot z=mu,\\
\dot r&=-4Hr+u^2+(bu+3HC)^2,\qquad P_{\rm int}=-\beta bu-3HC^2,\\
\dot e&=-H(3u^2+4r+3P_{\rm int}),\qquad \dot y=-2Hy,\\
H^2&=e(2+e)+\mu y^2-y,\\
\dot H&=y-2\mu y^2-(1+e)(3u^2+4r+3P_{\rm int}).
\end{aligned}
$$

The evolution preserves the constraint by differentiation. Use the acceleration equation through zeros of $H$.

## Sufficient initial data and conclusion

At a time $\tau_0$ after the pulse require the constraint, $r_0\ge0$, $H_0>0$, $y_0>0$, $\mu y_0\le1/2$ and $|x_0|<0.1$. Define

$$
L=E+m^2(xu+x^2/2)=u^2/2+z^2+mzu,\qquad
s_0=e_0+L_0+d_0^2.
$$

If $s_0\le1.9\times10^{-8}$, then $H$ must be negative at some elapsed time no later than

$$
\boxed{\displaystyle \Delta\tau_{\max}=\frac{H_0+3000L_0+d_0^2}{y_0}.}
$$

This conditional statement concerns exact solutions. Establishing that a particular numerical trajectory enters this region also requires resolving its positive curvature and its constraint.

## Energy estimates

Consider an interval with $0\le H\le 2\times10^{-4}$ and $|x|\le0.1$. These upper bounds hold initially since $r$ stays nonnegative, $e_0\le s_0$ and $H_0^2\le e_0(2+e_0)$. As $10^6\phi>3\times10^6$, the given coupling satisfies $|b|\le b_{\max}=10^{-8}$, and $|\beta|\le b_{\max}|x|$. Also $0.95E\le L\le2.05E$ because $|zu|\le E$.

Write $\delta=3H+b^2$. Differentiation gives

$$
\dot L=-(1+\delta-m^2)u^2-m^2z^2-m\delta zu-3Hbd(u+mz).
$$

The mixed term obeys $|m\delta zu|\le0.000016(u^2+z^2)$. Young's inequality applied to the two forcing terms gives

$$
3H|bd|(|u|+m|z|)\le0.1u^2+0.0001z^2+(22.5+56.25)H^2 b_{\max}^2d^2 .
$$

Consequently

$$
\dot L\le-0.897u^2-0.00238z^2+79H^2 b_{\max}^2 d^2
\le-0.002L+79H^2 b_{\max}^2d^2 .
$$

Define $J=4V-u^2-3P_{\rm int}$. The bounds $3|\beta bu|\le60b_{\max}^2 E$ and $9HC^2\le4.5Hd^2+0.72 b_{\max}^2 E$ imply

$$
J\le4.01E+4.5Hd^2\le4.3L+4.5Hd^2,\qquad
\frac{d}{d\tau}(a^4e)=a^4HJ .
$$

Set $\mathcal S=a^4(e+L+d^2)$. Since $(a^4d^2)^{\displaystyle\cdot}=-2Ha^4d^2$,

$$
a^{-4}\dot{\mathcal S}
\le(8.3H-0.002)L+H\big[(4.5+79b_{\max}^2)H-2\big]d^2\le0 .
$$

Thus while $H\ge0$, $e\le s_0(a_0/a)^4\le s_0$ and $\mu y\le1/2$. The constraint gives $H^2\le s_0(2+s_0)<4\times10^{-8}$ and $|x|\le\sqrt{2s_0}/m<0.004$. These strict bounds keep the solution in the region used for the estimates. The variables remain bounded on finite intervals, with $a$ positive and at most exponentially growing, so the smooth equations extend while $H\ge0$.

## A clock for the end of expansion

The constraint and acceleration equation combine exactly to give

$$
\dot H+2H^2=-y-2e^2+(1+e)J .
$$

For $N=a^2(H+3000L+d^2)$ this implies

$$
\begin{aligned}
a^{-2}\dot N
&\le-y-2e^2+\big[4.3(1+e)-3000(0.002-2H)\big]L\\
&\quad +H\big[\big(4.5(1+e)+237000 b_{\max}^2\big)H-4\big]d^2\\
&\le-y .
\end{aligned}
$$

Indeed $3000(0.002-2H)\ge4.8$ and both brackets are negative. Since $a^2y=1$, $\dot N\le-1$. Nonnegative $H$ implies $N\ge0$, and initially $e_0>0$ makes the inequality strict over a nonzero interval. The solution therefore cannot keep $H\ge0$ until $\tau_0+N_0$. The curvature term supplies the constant decrement. The bound diverges in the flat limit at fixed positive numerator.

## Independent limiting check

If $H\ge0$ forever, the estimate on $\mathcal S$ and the constraint give

$$
y/2\le y(1-\mu y)\le e(2+e)
\le(2+s_0)s_0 (y/y_0)^2,\qquad
y_\infty\ge \frac{y_0^2}{2(2+s_0)s_0}>0 .
$$

Hence $\int_{\tau_0}^{\infty}H\,d\tau=\tfrac12\log(y_0/y_\infty)$ is finite. Bounded $\dot H$ then implies $H\to0$. The forcing in the inequality for $\dot L$ tends to zero, so comparison with the decaying exponential gives $L\to0$. Thus $P_{\rm int}\to0$ and $r,e$ approach the same limit $e_\infty$, with $e_\infty(2+e_\infty)=y_\infty-\mu y_\infty^2$. In particular

$$
\lim_{\tau\to\infty}\dot H
=y_\infty-2\mu y_\infty^2-4e_\infty(1+e_\infty)
=-y_\infty-2e_\infty^2<0 .
$$

This also rules out approaching a static closed wall from the expanding side.
