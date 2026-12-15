# Which interior waves can reach the receiver by the turn?

Adopt the [spherical dust continuation](../../checkpoint_2026_12_14/tensor/PATHS.md) after the last emission, the [guarded oscillator backgrounds](../../checkpoint_2026_12_13/bath/TURN.md) and propagation no faster than light. The bounds include the specified finite mixtures and the exponential response at rate 100. Times $t$ are proper receiver times from reception of the last direct ray. These bounds hold across the allowed launch angles.

| Causal quantity | Lower bound | Upper bound |
|---|---:|---:|
| First minimum $t_b$ | 2.85 | 4.05 |
| Donor radius $R_*$ at the last event that can reach that minimum | 1.85 | 2.30 |
| Latest receiver departure $t_4$ allowing an immediate radial reply by $t_b$ | 0.60 | 0.713 |
| Minimum interior radius on the synchronized initial slice in the causal past of the receiver by $t_b$ | 0.75 | 1.10 |

Every path from the receiver at or after cutoff through the donor interior and back by the turn stays at radius **above 1.56** there. The regular center cannot contribute a return in this interval. Earlier waves in the interior collar can contribute. Causal access alone gives no amplitude.

## A sharper receiver clock

Use the total density $e$, scalar potential $V$ and proper field velocity $u$ from the turn calculation. For $y=a^2$, eliminating the exterior mass from the Friedmann and acceleration equations gives
$$
y''=2y[A-(1+e)u^2]-2,\qquad A=4V+2V^2-2(e-V)^2 ,
$$
with primes in receiver proper time. For constant $D>0$ write $C_D(t)=\cosh(\sqrt{2D}\,t)$, $S_D(t)=\sinh(\sqrt{2D}\,t)/\sqrt{2D}$. Then
$$
y'(t)=C_D(t)y'(0)+2S_D(t)(Dy(0)-1)
+2\int_0^t C_D(t-s)y(s)[A(s)-D-(1+e(s))u(s)^2]\,ds .
$$
The potential is at most $0.01272$, so $A<D=0.051204$. With $H(0)<-0.0134$, $a(0)<4.7$, the first two terms divided by $y(0)$ are below
$-0.0268 C_D+2(D-4.7^{-2})S_D$. This is negative through 2.85 since $S_D/C_D$ increases. The solution cannot turn earlier.

For the upper bound shift zero to shoulder exit, reached before 0.044. There $a_s>4.699-4.7(0.017)(0.044)>4.695$ and $H_s>-0.0149$. Until the turn, the earlier proof gives $e-V<0.00051$, $u>0$ and a filtered momentum $L$ with $0.32u<L\le u$, $L_s<0.028$, $L'\le0.0086-8u$. Thus
$$
\phi(t)-\phi_s\le(0.028+0.0086t)/8<0.009,\qquad
\int_0^t u^2 ds\le\frac{0.0086(0.009)+0.028^2/2}{8(0.32)}<0.000184
$$
for $t\le4$ before the turn. For the second inequality use $8(0.32)u^2\le L(0.0086-L')$ and integrate. The potential drops at most $0.008$ per field unit including the shoulder of width $0.00003$, so $A>D-bt$ with $D=0.05108$ and $b=0.000035$. If still contracting four units after exit, the formula at $t=4$ yields, with $C=C_D(4)$ and $S=S_D(4)$,
$$
y'(4)>2S(Da_s^2-1)-0.0298Ca_s^2
-2(4.7)^2\left[b(C-1)/(2D)+1.016(0.000184)C\right]>0.004 .
$$
The coefficient of $a_s^2$ is positive. This contradicts contraction and proves the upper time bound.

## Follow the last ray

Use the exterior null coordinates $U=T-x(r)$, $V_o=T+x(r)$, with $dx/dr=1/F_o$, $F_o=1+r^2-\mu/r^2$. The interior coordinates are $u_i=T_i-\chi(r)$, $v_i=T_i+\chi(r)$, with $\chi=\arctan r$. Synchronize $T=T_i=0$ at the donor event on the exterior cutoff slice. Let $R_e$ denote the donor radius at last emission and $\delta=x(a(0))-x(R_e)\in(0,0.0004)$. Thus $T_e=-\delta$, $U_e=U_w(0)$ and $V_{o,e}=V_{o,w}(0)-2\delta$, where $w$ denotes the receiver.

The [launch bounds](../../checkpoint_2026_12_12/coherent/ANGLES.md) give $9.391<\mu<9.402$, $4.6931<R_e<4.6966$, $0.489057<m<0.489059$ for the remaining dust mass. Use $F_i=1+r^2$, $\beta_{i,o}=\mu/(4m)\pm m/r^2$ and $k=\sqrt{\beta_i^2-F_i}$. For a dust event of radius $r$ define
$$
(\Delta U,\Delta V_o,\Delta T_i)(r)=
\int_r^{R_e}\left(\frac{1+\beta_o/k}{F_o},
\frac{1}{k(\beta_o+k)},\frac{\beta_i}{k F_i}\right)dr' ,
$$
evaluating each integrand at $r'$. These are the coordinate increases since emission. The latest contact obeys
$$
\Delta U(R_*)=\int_0^{t_b}\frac{dt}{a(1+e+H)}\in(0.596,0.896).
$$
Use $4.542<a<4.7$, $-0.017<H\le0$, and $0.013<e<0.016$ since density increases during contraction. The [arithmetic check](check_geometry.py) uses radius cells of width $10^{-4}$ and outward rounding on a $10^{-12}$ grid. It gives $\Delta U(1.85)>0.907$, $\Delta U(2.30)<0.590$, locating the unique contact. The corresponding latest launch satisfies
$$
\int_0^{t_4}\frac{dt}{a(1+e-H)}=\Delta V_o(R_*)-2\delta .
$$
Bounding the right side by the two radius endpoints gives the table.

At that contact $T_i^*=\Delta T_i(R_*)-d_0$, with $0<d_0<\delta$ since $dT_i/dT<1$ along the dust. Indeed $\beta/(\beta^2-k^2)$ decreases in $\beta>k$. The rectangles give $0.330<\Delta T_i(R_*)<0.4315$. In the initial interior slice the least causally accessible radius is $\tan L_*$ with $L_*=\chi(R_*)-T_i^*$. The departing radial ray attains this limit geometrically. For a two-way trip the interior advanced coordinate cannot be below $\chi(R_e)$ since it increases along the donor from emission, and $u_i\le-L_*$. Thus $2\chi\ge\chi(R_e)+L_*$. The [checker](check_geometry.py) bounds these angles by tangent differences. All radii here are background areal radii.

## A regular coordinate map at the moving interface

Along the dust parametrized by proper time $\sigma$, the derivatives of the retarded and advanced coordinates on each side are $1/(\beta_j-k)$ and $1/(\beta_j+k)$. Matching events defines $u_i=f(U)$ and $v_i=g(V_o)$. From emission through the last causal contact,
$$
0.37<f'=\frac{\beta_o-k}{\beta_i-k}<1,\qquad
0.94<g'=\frac{\beta_o+k}{\beta_i+k}<1,\qquad
f'g'=F_o/F_i .
$$
The product identity matches the two radial line elements on the interface. The bounds follow by checking $F_o/F_i>0.37$ and $1-2m/[r^2(\beta_i+k)]>0.94$ on the same radius cells. They ensure a nonsingular change of characteristic labels on this segment. They impose no continuity law on a gravitational master field.

## What input comes from the interior?

Here is a separate map for the interior [master wave](../scalar/MASTER.md) with zero mass in the potential. Set $\xi=u_i$, $\eta=v_i$ and $\Phi_{\xi\eta}=-W(\chi)\Phi$, where $W$ is one quarter of the interior wave potential. Use the donor graph $\eta=B(\xi)$ for $\xi_0=-\chi(R(0))\le\xi\le-L_*$, with $R(0)$ evaluated on the synchronized slice. It is strictly increasing. Prescribe the initial field $P(\chi)$ and time derivative $Q(\chi)$, together with a compatible donor trace $D(\xi)$. On $-\xi\le\eta\le B(\xi)$ set
$$
(l(\eta),E(\eta))=
\begin{cases}
(-\eta,P(\eta)),&\eta\le-\xi_0,\\
(B^{-1}(\eta),D(B^{-1}(\eta))),&\eta>-\xi_0 .
\end{cases}
$$
Two integrations along light rays give
$$
\begin{aligned}
A(\xi,\eta)&=\partial_\xi\Phi
=\tfrac12[Q(-\xi)-P'(-\xi)]-\int_{-\xi}^\eta W((v-\xi)/2)\Phi(\xi,v)\,dv,\\
\Phi(\xi,\eta)&=E(\eta)+\int_{l(\eta)}^\xi A(s,\eta)\,ds .
\end{aligned}
$$
These paths stay inside the indicated domain. At fixed degree the potential is bounded there because $\chi\ge L_*>0$ and the radius is finite. Substitution into the second equation bounds each successive difference by a constant times the integral in $\xi$ of the preceding supremum. Factorial convergence gives a unique continuous solution and continuous dependence. Use smooth data with corner compatibility for classical derivatives.

At the donor, with outward normal pointing to larger radius, the interior normal derivative is
$$
n_i(\Phi)=\frac{dD}{d\sigma}-\frac{2A(\xi,B(\xi))}{\beta_i-k}.
$$
This maps the initial interior data and a chosen trace to the interior derivative needed in a junction calculation. The trace must be solved for with the exterior field and the perturbed dust. Neither the radial coordinate matching nor this integral formula fixes it by itself.

## An exact wave for checking interior inputs

Setting the mass to zero in the [five-dimensional potential](../scalar/BULK_TEST.md) gives
$$
4W=(\ell+1/2)(\ell+3/2)\csc^2\chi-\tfrac14\sec^2\chi .
$$
A nonzero test solution is
$$
\Phi=e^{i(\ell+2)T_i}(\sin\chi)^{\ell+3/2}\sqrt{\cos\chi} .
$$
Its logarithmic radial derivative is $b=(\ell+3/2)\cot\chi-\tan\chi/2$. Hence $A=[i(\ell+2)-b]\Phi/2$, and its moving boundary data obey
$$
\frac{dD}{d\sigma}=\frac{i(\ell+2)\beta_i-kb}{F_i}\Phi,\qquad
n_i(\Phi)=\frac{-i(\ell+2)k+\beta_i b}{F_i}\Phi .
$$
The checker verifies the wave equation and both moving-frame identities for symbolic degree. Real and imaginary parts give independent phases of interior data. This test prescribes a trace for the interior equation alone. A coupled donor would generally produce a different trace.
