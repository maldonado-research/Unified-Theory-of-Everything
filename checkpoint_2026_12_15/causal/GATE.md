# Does the obstruction survive smoothing the material trigger?

**No, for freely specified incident data on the early vacuum triangle.** With a smooth transfer law a smooth incident profile can hide the rate through saturation in the first-order equations. But approaching the clamped cubic trigger forces a specific growth in the wave's third derivative. The result distinguishes a property of this transfer law from a restriction on gravity in general. The original quiet launch still lacks the independent wave required for cancellation.

## Keep the onset and saturation fixed in trigger coordinates

Use the [saturation calculation](JOINS.md), degree 2 through 48, with a fixed finite reservoir or the exponential comparison. Use a compact proper time interval from homogeneous activation to shortly after saturation, before the next join at $\phi=0.04 W$. Here $y=(d-d_0)/w$ denotes the trigger variable, $g=a^{3/2}q$ and $f(t)$ is the initial master profile parametrized by arrival time at the wall. Let $S$ denote the clamped cubic on $[0,1]$. For an even nonnegative smooth unit-integral density $\rho$ supported on $[-1,1]$, positive inside, set
$$
 S_\epsilon(y)=\int_{-1}^1 \rho(z) S((1+2\epsilon)y-\epsilon-\epsilon z)\,dz .
$$
This function is flat at both endpoints, monotone, zero at and below zero, one at and above one. It converges to $S$ in $C^1$, with uniformly bounded second derivatives. The integral of the gate on $[0,1]$ stays $1/2$ by symmetry. This does not hold the complete energy transfer history fixed.

The background and the matter equations with prescribed zero rate contrast remain on the same early branch for small $\epsilon$. The trigger is transverse since $\dot y=.01 X^2/w$ stays positive. To check the initially flat start, continue the early positive-field formulas smoothly across $\phi=0$ for the local ODE. Near activation the scalar obeys $\ddot\phi=50c^{-4}XS_\epsilon(y)$ plus terms bounded by a constant times $|\phi|+|u|$ and the oscillator amplitudes. With zero starting data, integration and Gronwall bound the states by a constant times the integral of the nonnegative source, uniformly on a short interval. Thus the error in $u$ is bounded by that integral times $O(t)$ and $u>0$ for small $t>0$. Continuous dependence on the remaining compact interval follows from uniform convergence of the vector fields and uniform local Lipschitz bounds. This keeps the original margins up to a time just beyond saturation. The time coordinate of saturation can change.

Since the gate is flat at activation, the pressure, velocity and expansion **contrasts** driven by the trigger have vanishing initial derivatives of every order. The compensated passive state with the gate off supplies these jets. Equations (1) and (2) of the [inverse](INVERSE.md) then give a smooth cancellation profile $f_\epsilon$ compatible with zero data at the corner. The fifth-order onset of the clamped inverse is a property of the limit. With zero independent incident wave the early response instead converges at fixed times to the corresponding clamped response by continuous dependence of the forward ODE and vacuum integrals. At any fixed sufficiently early positive time where the original response is strictly positive, it remains positive for sufficiently small $\epsilon$.

## Rate at which the required wave sharpens

Let $J=[f_*'']>0$ be the jump of the clamped cancellation profile at saturation, $t_b$ its saturation time and $\nu=\dot y(t_b)>0$ on that background. Label locations within the smoothed transition by
$$
 y_\epsilon(t_\epsilon(z))=\frac{1+\epsilon+\epsilon z}{1+2\epsilon},\qquad |z|\le1 .
$$
Then, uniformly on this layer,
$$
 \boxed{\epsilon f_\epsilon'''(t_\epsilon(z))\ \longrightarrow\ J\nu\rho(z).}
$$
In particular $\epsilon \|f_\epsilon'''\|_\infty\to J\nu\|\rho\|_\infty$ on our full interval, and
$$
 \epsilon\int |f_\epsilon'''(t)|^2dt\ \longrightarrow\ J^2\nu\int_{-1}^1\rho(z)^2\,dz .
$$
These norms refer to derivatives in the specified ray coordinate. They are not gravitational energy fluxes.

For a proof, put $v=(1+2\epsilon)y-\epsilon$. Differentiating the convolution gives
$$
 S_\epsilon'''(y)=(1+2\epsilon)^3\left[
 \frac6\epsilon\left(\rho(v/\epsilon)+\rho((v-1)/\epsilon)\right)
 -12\int_{0<v-\epsilon z<1}\rho(z)\,dz\right] .
$$
Indeed $S''$ jumps up by six at both ends. In the inverse equations $Y''$ depends affinely on $S_\epsilon''(y)$. The only such terms enter through $\ddot F$ and $\delta\dot F$ in [the jump proof](JOINS.md). Their coefficients involve the state, $S_\epsilon$ and $S_\epsilon'$ and have uniformly bounded first derivatives. All remaining terms in $Y''$ have uniformly bounded first derivatives too, by differentiating the smooth ODE on this branch. In the initial profile the coefficient is divided by $2g$ because $I$ contains $Y/(2g)$ and its other terms are integrals. The vacuum integral in $f-I$ has bounded third derivative since it needs at most two derivatives of the bounded field and kernel. Those field bounds follow by differentiating the triangular integral with bounded $Y,Y',Y''$.

Thus $f_\epsilon'''=b_\epsilon S_\epsilon'''(y)\dot y+O(1)$, with $b_\epsilon$ tending to $J/6$ on the saturation layer by the jump formula. On the activation layer the coefficient tends uniformly to zero since $u,\chi,v_{\rm mat}$ vanish at the initial point. Elsewhere $S_\epsilon'''$ is bounded. This proves the scaled profile and supremum statement. For the integral use $dt=\epsilon\,dz/[(1+2\epsilon)\dot y_\epsilon]$ on each layer.

## Numerical check at degree 20

[The checker](check_gate.py) uses $\rho=315(1-z^2)^4/256$ inside the interval and zero outside. It is $C^3$ and suffices for the third derivative limit. Integrate the exponential material model in the trigger coordinate with an adaptive eighth-order method, splitting at the edges of the polynomial pieces. Six-point Gauss quadrature integrates the polynomial pieces of the convolution exactly up to rounding. For the leading singular part use $\epsilon(Y/(2g))'''$ at the layer center, estimated by fitting a degree-eleven polynomial in scaled proper time to 17 values. Dividing by $J\nu\rho(0)\simeq1.393\,10^7$ gives the following ratios.

| $1/\epsilon$ | 40 | 80 | 160 | 320 | 640 |
|---|---:|---:|---:|---:|---:|
| Ratio | 0.99029 | 0.99687 | 0.99886 | 0.99954 | 0.99979 |

This is a test of the leading coefficient. The calculation changes the material law. The [approximation bound](SMOOTH.md) instead keeps the law fixed and varies only the incident profile. Neither argument constructs an external source that could send the required wave.
