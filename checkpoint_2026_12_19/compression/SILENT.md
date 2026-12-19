# A conserved source with no exterior signal

**Even an ideal receiver outside the matter need not see a change in a conserved scalar stress.** We construct a family whose stress and gravitational field are both confined to a chosen region of space and time. These sources obey the same linear conservation equations and radial tilt relation as the sheet calculation. They allow a freely programmed compression history. The construction does **not** establish this degeneracy for the two autonomous sheet laws compared in the wave experiment.

## The freedom that conservation leaves

Use the [mixed-order field equations](EINSTEIN.md) on a regular patch with $r>0$ and $\ell\ge2$. Write $f=1+r^2$, $x=\arctan r$, $k=\ell(\ell+2)$, $m=k-3$ and $w=r^2/(3f)$. A prime denotes $\partial_r$ and a dot denotes $\partial_T$. Keep $p_r=a=0$ and $t=w S$. Define
$$
 W=\frac{fJ}{r^2},\qquad L_m=S+3rf W .
$$
These are the angular displacement weighted by $\rho+p$ and the combination $\rho L$ if interpreted as a difference of sheet displacements. Energy conservation from a quiet past and the angular momentum equation give
$$
 d=-S'-3S/r+kW,\qquad c=-\ddot J-(wS)'-3wS/r .
$$
Insert them in the radial equation. The terms containing $S'$ cancel because $3w/r=r/f$. The remaining equation is
$$
 \ddot S+(6-k)S/3+3rf\ddot W+krf W=0.
$$
Thus **any smooth** $L_m$ gives a conserved source by setting
$$
 S=\frac{3\ddot L_m+k L_m}{2m},\qquad W=\frac{L_m-S}{3rf}
$$
and using the expressions above. The construction will use compact support strictly inside the material, where the common reference density can be taken positive.

## Moving time derivatives out of the source

Let $P=\sqrt r L_m/m$, $V=(k+3/4)\csc^2x-\tfrac14\sec^2x$. In the sign convention of [the source comparison](SOURCES.md), the wave equation is
$$
 (-\partial_T^2+\partial_x^2-V)\Phi
 =\frac{2fr^{3/2}}{m}(L_m'+rL_m/f-mW)
 =(\partial_T^2+2r\partial_x+f-k/3)P .
$$
Introduce
$$
 \begin{aligned}
 U_* &= V+r^2+k/3=(k+3/4)\csc^2 x+\tfrac34\sec^2 x+k/3-1,\\
 \mathcal A&=\partial_x^2-U_*,\qquad
 \mathcal D=\mathcal A-8f,\qquad
 \mathcal B=-2r\partial_x+r^2-1+2k/3,\\
 \mathcal G&=\partial_T^2+k/3-\mathcal B,\qquad
 u=\sqrt f\,\Phi,\qquad v=\sqrt f\,(\Phi+P).
 \end{aligned}
$$
Conjugation uses $\sqrt f\,\partial_x f^{-1/2}=\partial_x-r$ as an operator identity. The equation reduces to
$$
 \mathcal A u=\mathcal G v,\qquad
 \mathcal A(\sqrt f P)=(\mathcal A-\mathcal G)u .
$$
The latter is a spatial equation at each time. Since $U_*>0$, prescribing the full interior field $u$ and zero endpoint values for $P$ determines $P$ uniquely. Indeed, a homogeneous difference $z$ would satisfy $\int(|z_x|^2+U_*|z|^2)dx=0$. Exterior data lack this interior information.

## A local construction

Take **any** smooth seed $b(T,x)$ with compact support in an open rectangle inside the matter and after the initial slice. In products, each spatial operator acts on everything to its right. Set
$$
 \boxed{\begin{aligned}
 v&=\mathcal A f^{-1}\mathcal D b,\\
 u&=(\partial_T^2+k/3) f^{-1}\mathcal D b
       -(\mathcal B+4f)f^{-1}\mathcal A b .
 \end{aligned}}
$$
To verify it, use $r_x=f$ to expand both sides of
$$
 \mathcal B\mathcal D=\mathcal A(\mathcal B+4f).
$$
Equivalently $\mathcal B\mathcal A-\mathcal A\mathcal B=8\mathcal B f+4\mathcal A f$. This yields
$$
 \mathcal B\mathcal A f^{-1}\mathcal D
 =\mathcal A(\mathcal B+4f) f^{-1}\mathcal D +8\mathcal B\mathcal D
 =\mathcal A(\mathcal B+4f) f^{-1}\mathcal A .
$$
It follows that $\mathcal A u=\mathcal G v$ exactly. Read off $\Phi=u/\sqrt f$ and $L_m=m(v-u)/\sqrt{rf}$. Every operation is local. Hence the stress, the master field and the [reconstructed metric](EINSTEIN.md) vanish outside the original support. They vanish in a full neighborhood of the dust. In a causal problem with a unique solution and no other incoming wave, the constructed field itself solves the retarded problem with this stress.

For a nontrivial example, choose $b=(T-T_0)^2(x-x_0)^2/4$ near an interior event and multiply by a smooth compact cutoff equal to one there. At the event $v=0$ and $u=1/f$ from the mixed fourth derivative of $b$. Both the metric master field and $L_m$ are nonzero there. Varying the seed on disjoint rectangles gives independent invisible sources at the same degree.

## Which materials could produce this history?

At fixed material label the perturbation of the pressure ratio, multiplied by the reference density, is
$$
 \Pi=c-wd+w'S
 =-\frac{r^2}{f}(\partial_T^2+k/3) W
 =-\frac{r}{6mf^2}(\partial_T^2+k/3)(k-6-3\partial_T^2)L_m .
$$
For the [specific sheets](../../checkpoint_2026_12_18/medium/SCALAR.md), the additional equation is $\Pi=(\rho+p)[(\sigma_2-w)Z_2-(\sigma_1-w)Z_1]$, with $Z_i$ determined by the common incident wave and each material evolution. Conservation alone does not impose that equation. Here $\Pi$ can instead specify a small externally prescribed pressure change in material coordinates. A self-contained actuator with its own stress, energy budget, initial preparation and stability has not been constructed.

A useful restriction holds for any such compact return. With $\gamma=\sqrt{(k-6)/3}>0$, at each radius
$$
 \int e^{\pm\gamma T}\Pi(T,r)\,dT=0,\qquad
 \int e^{\pm i\sqrt{k/3}\,T}\Pi(T,r)\,dT=0 .
$$
These follow by integration by parts. A nonzero real $\Pi$ therefore changes sign at least twice in time. A single sign change at $T_*$ would contradict the vanishing integral with weight $\sinh(\gamma(T-T_*))$. Vanishing $\Pi$ at a radius would force $L_m$ to vanish there by uniqueness of the homogeneous time equation with zero past data. The moments follow from a compact return of the source variables. External silence alone need not imply them.

[Exact checks](check_silent.py) verify conservation, pressure factorization, the wave transformation, both differential operator identities and the nonzero example. They treat $\partial_T^2$ as a commuting formal variable and compare every spatial derivative coefficient. These are linear identities in a fixed harmonic. They give no claim of invisibility at nonlinear order, no proof of a stable physical realization and no assertion of historical novelty.
