# How accurately can a smoother wave imitate the cancellation?

The [jump](JOINS.md) forbids exact cancellation with a twice continuously differentiable incident profile. It does **not** force a fixed observable signal. There is a quantitative distinction between a bound on the second derivative and a bound on how fast that derivative can change.

Take one fixed harmonic covered by the jump proof, the specified matter input and an interval starting at activation and ending shortly after saturation, before the next join. Let $f_*$ be the [integrated inverse](INVERSE.md) that hides the expansion, $J=[f_*'']>0$ at saturation $t_b$. Use the initial ray parametrized by the proper time at which each ray reaches the wall. Assume smooth one-sided coefficients on both pieces and a finite reservoir. For $M>0$ minimize the maximum absolute expansion contrast over smooth incident profiles with the same initial corner data and $\|f'''\|_\infty\le M$. Denote the **infimum** by $r(M)$. In the fixed linear model, as $M$ grows,
$$
 0<c_1 M^{-3}\ \le\ r(M)\ \le\ c_2 M^{-3}.
$$
The constants depend on the interval and background, including the size of the jump. We impose no bound on the physical sources needed to generate a given profile.

## Two continuity estimates

Write differences at fixed matter initialization as $d=f-f_*$ and $\theta$ for the resulting rate contrast. In this paragraph all response variables in the estimates denote differences from the hiding solution. For some finite constants $A,B$ independent of the chosen wave,
$$
 \left\|\int_0^\cdot d(t)\,dt\right\|_\infty\le A\|\theta\|_\infty,\qquad
 \|\theta\|_\infty\le B\int |d(t)|\,dt.                                      \tag{1}
$$

For the first estimate the material difference is a linear ODE driven by $\theta$. It and its first derivative are bounded by a constant times $\|\theta\|_\infty$. The wall formula for $y=Y/g$ thus gives $y=b(t)\dot\theta+O(\|\theta\|_\infty)$ with bounded continuously differentiable $b=-9a^{7/2}/(k^2 m)$ and bounded $b'$. Integration by parts shows that the primitive of $y$ has the same bound. The integrated derivative $I$ differs from $y/2$ by $O(\|\theta\|_\infty)$, since $z-G\beta Y$ is a linear combination of $Y,\Delta$ with continuously differentiable background coefficients. In (2) of the inverse calculation, the first application of the double integral to $y(t)+I(s)-I(t)$ is bounded by the same order. Indeed integrate $y(\eta)-I(\eta)$ against the inner kernel by parts, and $I(\xi)$ against the integrated kernel by parts in the outer variable. Those kernels and first derivatives are bounded. All higher terms are bounded by the factorial series there. At $t=0$ this bounds $d-I$ and proves the first estimate.

For the second estimate evolve the material and $C$ forward with input $y$. Their differences and the output $\theta$ at time $t$ are bounded by a constant times $\int_0^t|y|$. The forward integral formula for $\Phi$ on $0\le t\le s$ implies
$$
 \int_0^s|\Phi(s,t)|\,dt\le C_0\left(|d(s)|+\int_0^s (|y|+|d|)\right).
$$
Indeed integrate the absolute values in the forward formula and apply Gronwall in $s$ to the integral on the left (the extra time length is bounded by the interval length). Thus $I-d$ is bounded by a constant times $\int_0^s(|d|+|y|)$. The wall equation for $y-2I$ costs at most a constant times $\int_0^s|y|$. Another application of Gronwall gives (1).

## Lower and upper estimates

Take the fourth difference with weights $(1,-4,6,-4,1)$ at $t_b+ih$ for $i=-2,\ldots,2$. A primitive of $f_*$ is a common cubic polynomial plus $J(t-t_b)_+^3/6+O(|t-t_b|^4)$. Its difference is $2Jh^3/3+O(h^4)$. For a primitive of an admissible $f$ the same difference has magnitude at most $Mh^4$ by four integrations of $f'''$. With $h=J/(3M)$, the difference of primitives therefore has fourth difference of magnitude at least $Jh^3/4$ for all sufficiently large $M$. The sum of the absolute weights is 16. Equation (1) gives the lower bound $J^4/(1728 A M^3)$.

Conversely use a smooth cutoff to blend smooth extensions of the two one-sided profiles on $|t-t_b|\le h$. Their difference and its first two derivatives there are $O(h^2),O(h),O(1)$ because the value and first derivative match. The blended third derivative is $O(1/h)$ and the profile error has integral $O(h^3)$. Choose $h$ equal to a sufficiently large fixed constant divided by $M$. Equation (1) gives the upper bound. The second derivative stays uniformly bounded in this construction.

This rate concerns a mathematical smoothness budget in a specified time coordinate. It is independent of the [grid refinement experiment](NUMERICS.md), which instead approximates the nonsmooth inverse itself. The [checker](check_smooth.py) verifies the constants, stencil and an explicit polynomial transition for the leading quadratic corner.
