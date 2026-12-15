# The most adverse density pattern with a given angular cutoff

The [previous threshold](../scalar/THRESHOLD.md) applies to one angular harmonic at a time. Here arbitrary mixtures are allowed. We minimize the proper derivative of local expansion at the turn under **both** choices of particle count. For an allowed maximum degree $m$ the extremizer is a cosine, which usually mixes two degrees.

## Assumptions

Keep the [analytic slice data](../scalar/BULK.md), including homogeneous scalar, proper field velocity and internal labels, initially round geometry, normal flow and zero expansion. Let $g$ be any real scalar polynomial on the unit three-sphere with angular degrees at most $m\ge2$ and $\|g\|_\infty\le d\le1/2$. The log material energy ratio is $f=g-C$, with either $C=0$ or $C=(4/3)\log\langle e^{3g/4}\rangle$ for fixed total count. The amplitude bound applies before the constant shift. Write $B=12a_b^2\dot H_b$, $h_b=e_b+p_b$, $\delta=R_b(e^f-1)$ and $M(f)=-3h_b\delta-2\delta^2$. The exact formula at zero expansion is
$$
 S=12a_b^2\mathcal D(\theta/3)=B+12a_b^2 M(f)-\Delta g+|\nabla g|^2/4 .
$$
Use the sphere Laplacian. The [finite oscillator bounds](../scalar/THRESHOLD.md) give $0.55<B<1.81$, $4.542<a_b<4.7$, $0<R_b<0.00051$, $0<h_b<0.00102$, $3h_b=3u_b^2+4R_b$. For $|f|\le1$, $|\delta|<2R_b$ and $-0.003<12a_b^2M'(f)<0$ since $M'=-(3h_b+4\delta)R_b e^f$.

## Exact minimization

About any pole let $\chi$ be angular distance and take
$$
 g_*=-d\cos(m\chi),\qquad C_*=C(g_*).
$$
Then the minimum over all allowed profiles and points is
$$
 \boxed{S_{\min}(d)=B-3m^2d+12a_b^2M(-d-C_*)}.
$$

Fix the point of evaluation. Average over rotations fixing this point. The value and Laplacian there are unchanged, the gradient vanishes, and the degree and amplitude bounds persist. Jensen's inequality implies that $C$ cannot increase. The derivative sign of $M$ then shows that this averaging cannot increase $S$. The averaged profile is a polynomial $p(\cos\chi)$ of degree at most $m$. At the pole $\Delta g=-3p'(1)$.

Interpolate at $z_j=\cos(j\pi/m)$, $0\le j\le m$. The comparator $p_*=-d T_m$ has values $-d(-1)^j$, where $T_m(\cos t)=\cos mt$. The differences $p(z_j)-p_*(z_j)$ have signs $(-1)^j$ or vanish. Let $E$ be the sum of their absolute values. The cardinal polynomials $l_j$ satisfy
$$
 (-1)^j l'_j(1)\ge1/2,\qquad \max_{[-1,1]} |l_j|\le2.
$$
Indeed let $W(z)=(z^2-1)U_{m-1}(z)$, where $U_j(\cos t)=\sin((j+1)t)/\sin t$. Then $W(\cos t)=-\sin t\sin(mt)$, so $W'(\cos t)=m\cos(mt)+\cot t\sin(mt)$ has magnitude at most $2m$ using $|\sin(mt)|\le m\sin t$. At the nodes $W'(z_j)=m(-1)^j$ in the interior and twice this at the endpoints. The mean value theorem applied to $l_j(z)=W(z)/[(z-z_j)W'(z_j)]$ gives the uniform bound. For $j>0$ use $l'_j(1)=2m/[(1-z_j)W'(z_j)]$. For $j=0$ use $l'_0(1)=\sum_{j=1}^m 1/(1-z_j)$.

Consequently $p'(1)-p_*'(1)\ge E/2$ and $\|p-p_*\|_\infty\le2E$. The count correction is 1-Lipschitz in the uniform norm by bounding the ratio of the exponentials. The two corrected values at the pole differ by at most $3E$. The change in $S$ is therefore at least $(3/2-0.009)E$. Since $T'_m(1)=m^2$, this proves the formula including the count correction.

For fixed count, set $v=3d/4$. In terms of modified Bessel functions $I_j(v)=\pi^{-1}\int_0^\pi e^{v\cos t}\cos(jt)\,dt$,
$$
 C_*=\tfrac43\log[I_0(v)+\mathbf 1_{m=2} I_1(v)].
$$
The normalized radial weight is $(1-\cos 2\chi)d\chi/\pi$. The expansion of $e^{-v\cos(m\chi)}$ has only multiples of $m$ and constant term $I_0(v)$. Only $m=2$ contributes the second cosine, with coefficient $-2I_1(v)$.

## Sharp scale and two tests

The first loss of strictly positive local acceleration occurs at the unique zero $d_*$ of $S_{\min}$, with
$$
 \boxed{\frac B{3m^2}<d_*<\frac B{3m^2-0.00083}}.
$$
For $d>0$, $-d-C_*<0$ by nonconstancy and $M(-d-C_*)>0$. The derivative of $C_*$ is zero or a positive-weight average of $-\cos(m\chi)$ of magnitude less than one. On the negative branch $|M'|\le3h_bR_b$, so the correction to $B-3m^2d$ starts at zero and its slope is between zero and $12(4.7)^2(6h_bR_b)<0.00083$. This proves the bracket and strict decrease. At the zero higher derivatives are needed to classify the event.

At $d=1/220$ all mixtures through degree 6 have $\mathcal D(\theta/3)>0.00022$ everywhere. But $g=-\cos(12\chi)/220$ gives $\mathcal D(\theta/3)<-0.00057$ at the pole. It uses only degrees 10 and 12 by $2T_{12}=U_{12}-U_{10}$. Both total volume minima persist by the [integrated bound](../scalar/BULK.md) since $|f|\le1$. The intermediate cutoffs depend on the background. These are restrictions on a prepared **log density**, independent of how the field was generated.

## Can a quadrupole make degree 20?

For a conditional selection rule let the sole angular seed be a real trace-free symmetric matrix $A$ with pattern $x^t A x$ on the unit sphere in four dimensions. Suppose the scalar response is rotation equivariant, with a Taylor expansion through order nine on the entire seed space and remainder uniformly bounded by $K\|A\|^{10}$ near zero. On a great circle generated by a plane rotation $O(t)$ the entries of $O(t)^t A O(t)$ have trigonometric degree at most two. Equivariance holds separately at each order by scaling. Thus each order $k$ restricts to degree at most $2k$. Averaging circles through any pole gives a polynomial in $\cos t$ of degree at most $2k$. Orthogonality to higher zonal harmonics at every pole excludes all higher degrees by the addition theorem. Antipodal symmetry excludes odd degrees. The degree 20 projection therefore has normalized $L^2$ norm at most $K\|A\|^{10}$. The polynomial $(x^t A x)^{10}$ realizes the angular possibility for $A=\operatorname{diag}(1,-1,0,0)$.

The actual clipped switches and zero inertia at first light do not ensure the required smoothness. Even the equivariant response $|x^t A x|$ can have high degrees at first order in positive amplitude. See [the project comparisons](SOURCES.md) for the distinction between incident and prepared angular data.
