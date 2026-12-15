# Can a map of local curvature scalars predict which region turns?

**No, even if every algebraic scalar of the four-dimensional Riemann tensor is known everywhere on the initial slice.** We give two examples that agree on such a map. At a particular point the four-dimensional curvature tensors themselves agree, yet the local volume has a bounce in only one of the two evolutions near the chosen time. In each example both total volumes turn.

This uses freely chosen analytic gravitational data in the [local extension](../reach/LOCAL.md). These include tensor degrees of freedom beyond a linear scalar harmonic. The result tests the information in curvature diagnostics. It makes no assertion that either history is produced by the original pulse.

## The tidal field seen on the shell

Use the round, initially shear-free data of the [marker experiment](../reach/MARKER.md). The material velocity $U$ is the slice normal initially. In Gaussian time let $L^i{}_j=H\delta^i_j+S^i{}_j$ be half the time derivative of the spatial metric with one index raised. Set $A=\partial_t S|_0$ by using the analytic shape metric $\widehat h(0)\exp(t^2A)$ as in the [tidal calculation](../reach/TIDES.md). The initial matter stress is isotropic, with zero flux. Use $W$ for the negative normal projection of the **bulk** Weyl tensor, and $\mathcal E,\mathcal B$ for the electric and magnetic parts of the **induced four-dimensional** Weyl tensor seen by $U$.

On the initial slice,
$$
 (W^i{}_j)_{\mathrm{TF}}=A^i{}_j,\qquad
 \mathcal E^i{}_j=-A^i{}_j/2,\qquad
 \mathcal B^i{}_j=0 .
$$
The first identity follows from the shell Gauss equation. To obtain the others, the temporal tidal curvature is $R^i{}_{0j0}=-\partial_t L^i{}_j-(L^2)^i{}_j$. Its trace-free part is $-A$. The spatial block of the four-dimensional Ricci tensor has trace-free part $A$ since the spatial Ricci tensor is isotropic. The Weyl subtraction adds half this Ricci part. The components $R_{0ijk}$ vanish by Codazzi since $L=H_0 I$ with constant $H_0$. This agrees with [the slicing formulas](SOURCES.md) using the effective induced stress.

For example, let $c_3$ denote the coefficient of proper time cubed in the angular contrast of the local expansion $\Theta=\nabla_aU^a/3$, and let brackets subtract the initial spatial mean. The [exact tidal correction](../reach/TIDES.md) becomes
$$
 c_3(A)-c_3(0)=\tfrac19D_iD_j\mathcal E^{ij}-\tfrac29[|\mathcal E|^2].
$$
Even perfect measurements of $|\mathcal E|^2$ miss the signed double divergence. The example below shows why adding more algebraic contractions need not help.

## Two initial shapes

Write a point of the unit three-sphere as $(w,x,y,z)$. Give the sphere physical radius $a$, so its metric is $a^2$ times the unit round metric. Two global unit, mutually orthogonal Killing vector fields are
$$
 X=(-x,w,-z,y)/a,\qquad Y=(-y,z,w,-x)/a .
$$
They are infinitesimal rotations with constant length, hence divergence free and geodesic. Put $T=X\otimes X-Y\otimes Y$, lowering indices with the physical metric where needed. It has zero trace, zero divergence and squared norm two. Take
$$
 f=w^2(1+x^2),\qquad A_\pm=\pm fT/a^2 .
$$
At each point exchanging $X,Y$ and reversing their orthogonal third direction is a proper spatial rotation taking one tensor to the other. In the full induced Riemann tensor the only dependence on $A$ is in $R^i{}_{0j0}$, since $H_t$ is the same in both examples, and Gauss and Codazzi fix the remaining blocks. Thus **all algebraic scalar contractions** of this curvature, including ones with the orientation tensor or $U$, agree pointwise.

This rotation cannot be implemented by a single isometry of the initial data. Such an isometry must preserve $f$, which is nonnegative and determined by $|A|$. The only maxima are $w=\pm1$, since $f\le 1-x^4$ with equality only at $y=z=0$. Near either maximum,
$$
 f=(1-x^2-y^2-z^2)(1+x^2).
$$
Its Hessian there has a unique null line, along $X$. On this line $A_+$ has eigenvalue $1/a^2$ and $A_-$ has eigenvalue $-1/a^2$. An isometry preserving $f$ must preserve the null line. This test compares the eigendirections with derivatives of $f$. Algebraic curvature scalars alone omit that alignment.

At the marked point $p=(0,1,0,0)$ even $A_\pm$ and their first spatial derivatives vanish. But
$$
 D_iD_j A_\pm^{ij}=\pm a^{-2}(X^2-Y^2)f,\qquad
 (D_iD_j A_\pm^{ij})(p)=\pm4/a^4 ,
$$
where $X^2$ denotes two directional derivatives. Along $X$ from $p$, $w$ changes at rate $-1/a$ and along $Y$ it has zero first derivative. Uniform spherical averaging gives $\langle f^2\rangle=1/8+2/64+3/640=103/640$, using the moments of squared coordinates of a uniform unit vector in four dimensions.

## A finite interval with different outcomes

Use the [uniform marker data and constants](../reach/MARKER.md) with $n=1$, $B=B_0$, $\kappa>0$ and $A_3$ the homogeneous cubic coefficient at $a_*$. For small positive $\delta$ choose
$$
 b=\frac{1}{9a_*^4},\qquad
 a^{-2}=\mathcal L_0-\kappa\delta,\qquad
 H_0=-\kappa\delta^2/2-(A_3-b)\delta^3 .
$$
All the material begins contracting. For a total rate use one third of the logarithmic derivative of either the volume of the slice of synchronized material clocks or the sum of local rest volumes, as in the [clock comparison](../reach/CLOCKS.md). At proper time $\tau=\delta+s\delta^{3/2}$, on bounded $s$ intervals, the limits of the rates divided by $\delta^3$ are

| Rate | Limit |
|---|---|
| Local rate $\Theta_\pm$ at $p$ | $(1\mp2)b-\kappa s^2/2$ |
| Either total rate, for either sign | $(1-103/640)b-\kappa s^2/2$ |

Indeed the homogeneous limit is $b-\kappa s^2/2$ by the completed square in the marker calculation. The local cubic change is $-(D_iD_jA^{ij}+|A|^2)/18$ by Eq. (1) of the tidal calculation with zero scalar gradient. At $p$ only the double divergence survives. For either total rate the change is $-\langle|A|^2\rangle/18$ by the fourth volume derivative in the same calculation. The coefficients of lower order are unchanged. The analytic families have bounded higher derivatives on a common small interval, so the limits hold with two $s$ derivatives. In particular, the simple zeros persist. The rates are strictly concave in a common short proper-time interval since their second derivatives tend to $-\kappa$ at the initial limiting state.

The $+$ trajectory remains contracting at $p$ through the nearby period of overall growth, since even its local maximum rate is negative. The $-$ trajectory has a local volume minimum followed by a maximum at $p$. At $s=0$ both totals grow in both examples while the two local signs differ. The strict signs there persist on a neighborhood of $p$. This is a tuned short-time statement. It requires neither collapse to a singularity nor a long period of expansion.

[The symbolic check](check_observer.py) tests the curvature decomposition, rotation, vector fields, derivatives, spherical moments and scaling limits. A signed spatial map of the tensor $\mathcal E$ with its derivatives would distinguish the pair. A causal prescription of the incoming gravitational data can restrict the choice of $A$ independently.
