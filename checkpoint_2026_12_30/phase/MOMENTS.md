# A degree threshold for what the velocity moments determine

In the [regular sphere](SPHERE.md), suppose the distribution divided by energy is polynomial of degree at most $d$ in $J=L^2$, with arbitrary sufficiently smooth energy coefficients. The background is known. For $n\ge1$ the complete energy-weighted velocity moment of order $2n$ at every radius determines all the coefficients when $d\le n$. At degree $n+1$ there are distinct nonnegative distributions with identical stress and **all** even moments through order $2n$. Thus this threshold is sharp for the entire class. Odd moments vanish by symmetry. This is an ideal identifiability statement. Taking derivatives or extrapolating a polynomial can amplify error.

## Moment identities

Keep $x,y$ independent until the last step. Write
$$
 M_{j,b}=\int f\frac{p_r^{2(j-b)}p_\perp^{2b}}{W^{2j-1}}\,d^3p,\quad
 0\le b\le j,\qquad M_j=M_{j,0}.
$$
Thus $M_0=\rho,\ M_1=P,\ M_{1,1}=2P_t$ and $(M_{2,0},M_{2,1},M_{2,2})=(A,B,C)$ in [the local test](AXIAL.md). Tangential rotation invariance fixes the tensor from these scalars. With $\mathcal D=y\partial_y$,
$$
 M_{j,b}=\left[\prod_{i=1}^b\frac{\mathcal D+i}{j+1/2-i}\right]M_j,\qquad
 (2j-3-2x\partial_x)M_j=(2j-1)M_{j-1}. \tag{1}
$$
Indeed the $l$ term of $M_{j,b}$ is
$$
 \pi\,\mathrm B(j-b+1/2,l+b+1)\,\frac{y^l}{x^{l+2}}
 \int_x^Q (q-x)^{l+j+1/2}q^{1-j}g_l(q)\,dq .
$$
The beta ratios give the first identity. Differentiating the $b=0$ expression and using $x=q-(q-x)$ gives the second. The zero boundary value at $x=Q$ then gives, for $j\ge2$,
$$
 M_j=\frac{(2j-1)!!\sqrt{x}}{2^{j-1}(j-2)!}
 \int_x^Q \left(1-\frac{x}{t}\right)^{j-2} P(t,y)t^{-3/2}dt . \tag{2}
$$
For $j=2$ this is the integrating-factor solution of (1). Differentiation verifies the recursion for every higher $j$.

## Recovery through degree n

At each $1<x<Q$, data at $y=Y(x)>0$ provide the $n+1$ angular components in (1). They are a triangular system for the $y$ derivatives of $M_n$ through order $n$ there. The diagonal entry at order $b$ is $Y^b/\prod_{i=1}^b(n+1/2-i)$, which is nonzero. Thus they determine the entire polynomial in $y$ whenever its degree is at most $n$. Applying the second equation of (1) successively at fixed $y$ recovers $P(x,y)$. For each $l$, the Abel integral (1) of [SPHERE](SPHERE.md) is injective. Integrate its right side once more against $(x-q_0)^{-1/2}$ on $q_0<x<Q$. The result divided by $c_l$ is
$$
 \mathrm B(1/2,l+5/2)\int_{q_0}^Q(q-q_0)^{l+2}g_l(q)\,dq.
$$
Differentiate $l+3$ times in $q_0$ to recover $g_l$ almost everywhere. This argument permits the fractional edge behavior of the example. Endpoints have no independent weight for the functions considered here.

In particular, if the stress alone is fixed and $d=2$, then $\delta P$ and $\partial_y\delta P$ vanish at $Y(x)$, so $\delta P=h(x)(y-Y(x))^2$. Hence the [two-station averages](NOISE.md) apply to the whole stress-equivalent quadratic family.

## Explicit failure at the next degree

Starting from the [Newtonian precedent for powers vanishing on the curve](CONTEXT.md), we add derivatives in inverse squared lapse to hide a prescribed number of relativistic moments. Choose a smooth nonzero bump $\eta$ compactly supported in $(1/Q,1)$. Put $u=1/x$, $Z(u)=Y(1/u)$ and define at fixed $y$
$$
 G(u,y)=\eta(u)(y-Z(u))^{n+1},\qquad
 \delta P(x,y)=x^{-1/2}\partial_u^{n-1}G(u,y).
$$
At $y=Y(x)$ at least two powers of $y-Z$ remain. Value and first partial derivatives vanish, preserving the full stress. Substitute this change into (2). With $v=1/t$ the remaining integral is
$$
 \int_{1/Q}^{u}(1-xv)^{j-2}\partial_v^{n-1}G(v,y)\,dv .
$$
For $2\le j\le n$, integration by parts leaves exactly
$x^{j-2}(j-2)!\,\partial_u^{n-j}G(u,y)$. The lower boundary is zero by support. The expression has at least $j+1$ factors of $y-Z(u)$, so all angular components in (1) vanish on the physical curve. At $j=n+1$ the integral instead becomes
$$
 x^{n-1}(n-1)!\int_{1/Q}^{u}G(v,y)\,dv.
$$
For a nonnegative nonzero bump this is nonzero at $y=Z(u)$ past the bump, by strict monotonicity. For $n=1$ the same conclusion follows from (2) with $j=2$ without integration by parts.

The highest power of $y$ in $\delta P$ has coefficient $x^{-1/2}\eta^{(n-1)}(1/x)$, not identically zero. Invert each coefficient by (5) in [SPHERE](SPHERE.md). The inverse functions are bounded and vanish above some $q_*<Q$ since all input derivatives are smooth and compactly supported. The attainable $J$ is bounded on $1\le q\le q_*$, and the isotropic base coefficient has a positive lower bound there. Both signs of a sufficiently small nonzero perturbation therefore give nonnegative distributions. The same metric solves Einstein's equations exactly. This construction works for each finite $n$ separately.

Consequently even the [complete initial tidal derivative](AXIAL.md) cannot separate every distribution of degree three. It is sensitive to fourth moments and lower quantities. The [higher derivative calculation](HIGHER.md) addresses the next orders at the initial instant. [Symbolic checks](check_moments.py) exercise the angular and radial identities and the threshold.

## The sign-change bound is attained

For each $n\ge2$ there is a matched pair with equal stress and equal lower moments whose tangential contrast at order $2n$ changes sign **exactly** $n$ times. This saturates the [transport lower bound](REPLAY.md). The following profiles differ from the numerical table.

Use the preceding failure construction with $n-1$ in place of $n$. Choose $0<c<Y(Q)$, an integer $s\ge 2n+6$ and
$$
 \eta(v)=-Z'(v)\,[c-Z(v)]_+^s,\qquad 1/Q\le v\le 1 .
$$
Here the bump extends to the regular center. Only lower-limit vanishing at $1/Q$ is used in the integration by parts. The finite differentiability at $Z=c$ suffices because applying $n-2$ derivatives and then up to $n+3$ more in (5) still leaves at least five powers there. Its upper energy cutoff lies below $Q$, and the same boundedness and small-amplitude positivity argument applies.

Write $m_b=\Delta M_{n,b}/N^{2n-3}$ on the physical curve. The next-order formula above cancels the lapse power in $m_0$. Changing variables from $v$ to $Z(v)$ leaves, up to a nonzero constant,
$$
 m_0(y)\propto\int_y^c (y-z)^n(c-z)^s dz
 \propto (c-y)^{n+s+1}\quad (0\le y<c)
$$
and zero beyond. In squared radius the transport recursion is $(y\partial_y+b+1)m_b=(n-b-1/2)m_{b+1}$. Consequently
$$
 m_n(y)\propto \frac{d^n}{dy^n}\big[y^n(c-y)^{n+s+1}\big].
$$
After factoring out $(c-y)^{s+1}$ the remainder has degree $n$. Integrating by parts $n$ times shows orthogonality to all lower powers under the positive weight $(c-y)^{s+1}$. Thus it has exactly $n$ simple sign changes inside $(0,c)$. This is the shifted Jacobi polynomial construction. The zero region outside the support adds none.
