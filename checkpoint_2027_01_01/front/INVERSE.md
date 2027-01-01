# How many leading signals are needed?

**Sharp count for polynomial scans.** Suppose the static spherical geometry and stress are known and the time-even distribution is polynomial of degree at most $d\ge2$ in $J=L^2$. Then **$d-1$ scalar profiles suffice**. One can use the odd preparations $a_j=v^{2j-1}(1-v^2)$ for $1\le j\le d-1$, each of which preserves the entire stress initially. Even an arbitrary choice of fewer smooth linear combinations of finitely many $m_j$ and the geometric signal $I$ cannot distinguish the whole class. The coefficients in the combinations may depend on radius.

A profile means the calibrated leading tidal coefficient obtained by moving the outer edge of the drive through the sphere in repeated experiments, dividing out the known factors in [FRONT](FRONT.md) or [VACUUM](VACUUM.md). The result counts independent scalar functions of edge position. It gives no lower bound on the number of launches if independent angular patterns are multiplexed. It concerns neither the entire waveform nor general velocity weights. The geometric measurement compares two responses with identical initial gravitational data. Exact inversion need not be stable.

## Assumptions and integral transform

Use the [compact sphere](../../checkpoint_2026_12_30/phase/SPHERE.md) with $x=N^2$, $y=r^2$, $x=X(y)$, $Y=X^{-1}$, $1<x<Q=2$. Consider admissible distributions as in that construction with a common stress and $C^d$ augmented pressure coefficients on the interior, whose differences vanish for $x$ above an interior cutoff. More generally the argument needs smooth $Y$ with positive derivative and regularity up to the outer integration endpoint. For the lower bound, it suffices to construct examples on the displayed sphere. Inaccessible phase points and changes on sets of measure zero are immaterial.

The stress fixes the value and first partial derivatives of the extended pressure along the physical curve. The difference therefore factors as
$$
 \Delta P(t,y)=\sum_{l=2}^d h_l(t)(y-Y(t))^l .
$$
For constructive recovery, first subtract any pressure extension with the given value and first derivative there, for instance that of a specified reference model. An affine Taylor extension also works when the residual meets the endpoint assumptions. From the [moment identities](../../checkpoint_2026_12_30/phase/MOMENTS.md), at fixed $y$ before restriction,
$$
 \Delta m_j=C_j\sqrt x\int_x^Q(1-x/t)^j\mathcal A\Delta P(t,y)t^{-3/2}\,dt,\quad
 C_j=\frac{(2j-1)!!}{2^{j-1}j!},\quad
 \mathcal A=(y\partial_y+1)(y\partial_y+2).
$$
This includes $j=0$, $C_0=2$. For this section alone $u=1/x,\ v=1/t,\ v_0=1/Q,\ Z(v)=Y(1/v)$ are integration coordinates and a radius function. Write $f_l(v)=v^{-1/2} h_l(1/v)$. Divide the data by $C_j\sqrt x\,x^j$ to get
$$
 d_j(u)=\sum_l\int_{v_0}^u K_{jl}(u,v) f_l(v)\,dv,\quad
 K_{jl}=(u-v)^j [\mathcal A(y-Z(v))^l]_{y=Z(u)}.                          \tag{1}
$$

## Why the odd preparations suffice

Let $F_l$ be the $(l-2)$-fold integral of $f_l$ from $v_0$, taking $F_2=f_2$. The first nonzero diagonal term of $K_{jl}$ is
$$
 l(l-1) Z(u)^2 Z'(u)^{l-2}(u-v)^{j+l-2}.
$$
Indeed $\mathcal A=y^2\partial_y^2+4y\partial_y+2$. Integrate by parts $l-2$ times in (1). At the lower endpoint the primitives vanish, and at the upper endpoint the kernel has enough zeros. The new kernel $H_{jl}=(-\partial_v)^{l-2}K_{jl}$ has order $j$ on the diagonal. Differentiate $j+1$ times with respect to $u$ **after** the curve restriction. This gives
$$
 d_j^{(j+1)}=\sum_l\left[D_{jl} F_l(u)+
   \int_{v_0}^u \partial_u^{j+1}H_{jl}(u,v)F_l(v)\,dv\right],\quad
 D_{jl}=l(l-1)Z^2 Z'^{l-2}(j+l-2)! .
$$
After removal of the column factors and division by $j!$, the columns are monic polynomials in $j$ of consecutive degrees $0,\ldots,d-2$. Their determinant is the Vandermonde product for **any distinct** $d-1$ nonnegative indices. On every compact integration interval ending before $u=1$, $Z>0$ and $Z'\ne0$. Thus $D^{-1}$ is bounded there. The resulting second-kind Volterra system determines all $F_l$ uniquely by iteration with the usual factorial bound on successive integrations, or by Grönwall for uniqueness. Differentiate back to recover $h_l$, then apply [Abel inversion](../../checkpoint_2026_12_30/phase/SPHERE.md) to recover the distribution. The center is reached by a limit. Neither the vanishing factor $Z^2$ there nor the derivatives in the algorithm justify a uniform error bound for noisy data.

One can also replace the row $j=0$ by the [geometric difference](GEOMETRIC.md). Indeed [its pressure formula](SUM_RULES.md) gives $\Delta I/(2u)$ by replacing $(u-v)^j$ in (1) by $v^{-3/2}$. After the same integrations and one derivative its diagonal is exactly the $j=0$ row times $u^{-3/2}$. Thus one geometric profile plus $d-2$ distinct positive indices suffices.

## Why fewer profiles can fail

Fix any $k<d-1$ such scans and let $J_0$ be the largest index entering them (take zero for no scans). Seek smooth compactly supported coefficients $g_l$ strictly inside the interval and write
$$
 G(v,y)=\sum_{l=0}^d g_l(v)y^l,\qquad
 v^{-1/2}\Delta P(1/v,y)=\partial_v^{J_0+1}G(v,y).
$$
Impose two conditions, vanishing of this derivative and its first $y$ derivative at $y=Z(v)$. The first partial in $v$ of the transformed pressure then also vanishes by the chain rule, giving identical stress. Integrate (1) at fixed $y$ before restriction. Since all lower boundary values vanish, the normalized measured differences for index $j$ reduce to
$$
 j!\,[\mathcal A\partial_u^{J_0-j}G(u,y)]_{y=Z(u)} .
$$
To include the geometric signal in the same argument, replace the preceding $G$ by $\widehat G=v^{J_0+5/2}\partial_v G$. The polynomial rows are still local in the jets of $G$. For the extra kernel $v^{-3/2}$, integrate by parts $J_0+1$ times. Only the upper endpoint terms and a constant multiple of $\int_{v_0}^u\mathcal A\partial_v G\,dv$ remain, since the differentiated weight is proportional to $v^{-J_0-5/2}$. This integral is itself local at the upper endpoint. The substitution is injective on compact functions.

Setting the $k$ linear combinations to zero, including any known row factors, adds $k$ homogeneous ordinary differential equations. There are $m=k+2$ equations and $n=d+1>m$ coefficient functions. Counting functions alone would not prove that compact solutions exist.

Here is a local argument that supplies them. Denote the differential matrix by $L$ and its formal adjoint by $L^*$. Seek a row $B$ of $n$ differential operators of order at most $b$ such that $BL^*=0$. With all unknown coefficients on the **left** of the derivatives in $B$, equating powers of the derivative gives pointwise linear equations without derivatives of the unknowns. There are $n(b+1)$ unknowns and at most $m(b+1+\operatorname{ord}L)$ equations. Choose $b$ large enough for a surplus. On an open subinterval of maximal rank a nonzero minor permits a smooth nonzero solution by elimination (rank zero is immediate). Taking the adjoint gives $LB^*=0$ there. Apply $B^*$ to a scalar smooth bump whose jet at a point makes one component nonzero. Extending by zero gives the desired compact vector $g$. In fact one can use disjoint subintervals.

A nonzero compact $G$ cannot have identically zero $(J_0+1)$st derivative. Its pressure is realized by the same Abel inverse, which is bounded on $1\le q\le Q$ and vanishes above an interior cutoff because the pressure coefficients are smooth compact bumps. On the remaining accessible compact set, the isotropic distribution is bounded away from zero. A sufficiently small signed multiple thus gives a nonnegative competitor. A nonzero inverted polynomial at an interior energy cannot vanish on its entire accessible interval of $J$. This completes the lower bound, including radial mixing of arbitrarily high finite indices.

[Check the kernel and determinant](check_inverse.py) · [A compact counterexample by exact local elimination](check_sharp.py) · [What infinitely many profiles recover without a degree bound](NULL.md)
