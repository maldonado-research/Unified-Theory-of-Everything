# Measuring a pressure perturbation from two local tidal readings

**A pair of interior stations can determine an exact cell average in the ideal initial-data experiment.** Measuring only the radial fourth moment would require three differentiations to recover a point value. A particular combination of moments reduces the task to one difference. A purely spherical choice of initial deformation can measure that combination directly.

Use $8\pi G=1$, $\Lambda=0$, $x=N^2$, $y=r^2$, with $x=X(y)$ increasing and inverse $y=Y(x)$ in the occupied region. Take $Q=2$, $d=Y(Q)$, and use a compact band inside $0<y<d$ with $X'>0$. Write $A,B,C$ for the **differences** of the radial, mixed and tangential fourth moments in [the tidal experiment](AXIAL.md). Geometry and the lower moments agree and are assumed known. All statements concern the difference
$$
 \delta P(x,y)=h(x)(y-Y(x))^2,\qquad
 H(v)=h(X(v))X'(v)X(v)^{-3/2}.
$$
The estimated quantity is an average of $H$ in squared radius. Equivalently
$\int_l^r H(v)dv=\int_{X(l)}^{X(r)}h(x)x^{-3/2}dx$
for cell endpoints $l,r$ in the $y$ coordinate.

## Extracting a tail integral

Define
$$
 D(y)=\tfrac32\sqrt{X(y)},\qquad
 L_j(y)=\int_y^d(v-y)^jH(v)\,dv .
$$
Before restriction to the profile the radial moment is
$\tfrac32\sqrt{x}\int_x^Q (y-Y(z))^2 h(z)z^{-3/2}dz$.
Act with $\tfrac23(1+y\partial_y)$ for $B$ and $\tfrac43(1+y\partial_y)(2+y\partial_y)$ for $C$, holding $x$ fixed. Restriction to $x=X(y)$ gives
$$
 A=D L_2,\quad B=\tfrac23 D(L_2-2yL_1),\quad
 C=\tfrac83 D(L_2-4yL_1+y^2L_0).
$$
Thus
$$
 L_1=\frac{A-3B/2}{2Dy},\qquad
 \boxed{L_0=\frac{A-3B+3C/8}{Dy^2}},\qquad
 \overline H_{[l,r]}=\frac{L_0(l)-L_0(r)}{r-l}.
$$
The $y^{-2}$ amplification discourages placement near the center. Directly differentiating $A(y)$ after restriction would introduce unwanted lapse derivatives.

## Error models and an alternative preparation

Let $S=A-3B+3C/8$. For errors of Frobenius norm at most $e$ in the full fourth moment tensor, the error in $S$ is at most $\sqrt{35/8}\,e$. Indeed the squared norm on spherical components is $A^2+3B^2+3C^2/8$, by counting the symmetric components. Orthogonal projection onto this symmetry cannot increase the norm. The extremal error direction $(1,-1,1)$ is trace-free. For separate component bounds $|\delta A|,|\delta B|,|\delta C|\le e$ the corresponding constant is $35/8$.

More directly, take errors of at most $\eta$ **per entry** in the calibrated tidal response $U=\Delta J/(\varepsilon\lambda)$, including the subtraction. This assumes simultaneous proper-time derivatives at the initial instant and exact calibration of $\varepsilon$, $\lambda$ and geometry. It does not model the error of estimating a derivative from noisy times.

1. **Combined axial and spherical preparation.** On the band and ray specified in [the tidal derivation](AXIAL.md),
$$
 2U_{rr}=A-C,\qquad -2U_{\theta\theta}=A+B,\qquad 2U_{r\phi}=B .
$$
Using the radial reading in place of the off-diagonal angular reading gives
$$
 S=-\frac{3U_{rr}+11U_{\theta\theta}+35U_{r\phi}}4,
 \qquad |\delta S|\le\frac{49}4\eta .
$$
At $0<F\le1$ this bound is sharp even if every component is read. A moment error $(4,-2,6)\eta$ produces absolute errors $\eta$ in the three entries and the second angular diagonal, and $9\sqrt F\,\eta/16$ in $U_{\theta\phi}$. No other entry exceeds $\eta$.

2. **Direct spherical preparation.** Drop the axial pattern. Take $k=\operatorname{diag}(a,b,b)$ in the orthonormal radial and two tangential directions. Define
$$
 z=-\frac{6+\sqrt{30}}4,\qquad t=3+z\in(0,1),\qquad
 b(r)=z a_0(r/r_0)^{1/z-1}\chi(r),\qquad a=b+r\,db/dr ,
$$
where $r$ here denotes areal radius, $r_0>0$, $a_0\ne0$ and $\chi$ is a smooth cutoff supported away from the center inside positive density, equal to one throughout the band. This satisfies the momentum constraint everywhere. Recompute the density factor $\lambda$ of [the initial slice](AXIAL.md) for this $k$ and keep $\varepsilon$ small enough for positivity. On the band $b=za$. The two diagonal readings obey
$$
 \frac{2U_{rr}}a=A+(z-1)B-z C,\qquad
 -\frac{2U_{\theta\theta}}a=A+z B .
$$
As $z-t=-3$ and $-zt=3/8$,
$$
 \boxed{S=\frac2a\left[tU_{rr}-(1-t)U_{\theta\theta}\right]},
 \qquad |\delta S|\le\frac{2\eta}{|a|}.
$$
Opposite diagonal errors attain the bound, for example by changing $A$ alone. This preparation does not give all three moments separately. The two preparations have different deformation norms, cutoffs and $\lambda$. Their constants do not compare required physical effort.

## What is sharp with finite readings?

If the local error bound for $S$ is $e_S(y)$, put $E_0(y)=e_S(y)/(D(y)y^2)$. At endpoints with independent deterministic error allowances the worst error of the cell average is
$$
 \frac{E_0(l)+E_0(r)}{r-l}.
$$
This is also a minimax bound for finite stations in the unrestricted signed linear problem. In particular, adding interior stations cannot improve this worst error for that exact cell average under these assumptions.

For the proof, let $y_1<\cdots<y_n<d$ be all observed sites, including the endpoints of interest. Smooth signed $H$ can realize arbitrary triples $(L_0,L_1,L_2)$ at these points. Start at the last point, writing $y_{n+1}=d$, and work backward. A correction supported inside $(y_i,y_{i+1})$ leaves every later reading unchanged. Use a positive smooth bump on a subinterval times a quadratic in $v-y_i$. The map from the three coefficients to the three moment corrections is a positive definite Gram matrix since no nonzero quadratic vanishes on an interval. The triangular moment formulas are invertible for $y_i>0$. Choose the extremal moment errors at each endpoint with opposite signs, zero at all other stations. The resulting $H$ and $-H$ are indistinguishable at zero displayed data, while their target averages are separated by twice the stated bound. The same argument applies to the other exact averages below using the indicated data channels.

This argument is local in amplitude if the signed perturbations must arise from two nonnegative particle distributions. It requires the constructed smooth directions to be admissible after scaling, and it gives no fixed positivity radius uniform in station placement. Restrictions such as a prescribed smoothness bound can lower the minimax error.

## Resolution when smoothness is known

Let $|H'|\le K$ on each stencil and let $E_j$ bound the absolute error of each inferred $L_j$ used there. For a step $s$ in squared radius, define $\Delta_s f(y)=f(y+s)-f(y)$. The centered rule with sites starting at $y$ estimates the value at $y+(j+1)s/2$ by
$$
 \frac{(-1)^{j+1}\Delta_s^{j+1}L_j(y)}{j!\,s^{j+1}} .
$$
It exactly averages $H$ against the law of $y+s(U_1+\cdots+U_{j+1})$ for independent uniform $U_i$ on $[0,1]$. This follows by repeated integration of $L_j^{(j+1)}=(-1)^{j+1}j!H$. For $j=2$ this is a quadratic B-spline average using $A$ alone. For $j=1$ it is a triangular average using $A,B$. For $j=0$ it is the cell average from $S$.

| Tail used | Sites | Error bound for centered point | Step minimizing the displayed bound |
|---|---:|---:|---:|
| $L_2=A/D$ | 4 | $13Ks/32+4E_2/s^3$ | $(384E_2/(13K))^{1/4}$ |
| $L_1$ | 3 | $Ks/3+4E_1/s^2$ | $(24E_1/K)^{1/3}$ |
| $L_0$ | 2 | $Ks/4+2E_0/s$ | $(8E_0/K)^{1/2}$ |

The bias constants are the mean absolute deviations of the three centered sums of uniforms. A V-shaped Lipschitz function attains the bias, or smooth approximations approach it. The error terms add absolute binomial weights. The step formulas assume positive $K,E_j$, a common allowance across each stencil held fixed as $s$ changes and sufficient room inside matter. They optimize these rules only. For variable allowances use the weighted sum at the actual sites. The two-point optimum gives point error at most $\sqrt{2KE_0}$, showing how the added information changes resolution. See [exact checks](check_noise.py).

### A sharp pointwise result for tail-only data

Suppose only $L_0$ is supplied, with a uniform error budget $E_0$ even if a continuum of radii is read. The bound $\sqrt{2KE_0}$ is minimax when there is enough room around the target $m$. Set $a=\sqrt{2E_0/K}$ and fit $[m-a,m+a+\sqrt2a]$ inside the band. Take the positive triangular tent $K(a-|v-m|)_+$ and subtract a tent of the same slope magnitude with half-width $a/\sqrt2$ starting at $m+a$. Their areas are $2E_0$ and $E_0$. The function has Lipschitz constant $K$, value $\sqrt{2KE_0}$ at $m$, and every tail integral lies between $-E_0$ and $E_0$. Both signs can therefore yield identically zero measured tails. The two-point rule at $m\pm a$ matches this lower bound. This last result is for the Lipschitz class with tail-only observations. Retaining other channels, or imposing a particular family of admissible distributions, can change the bound.
