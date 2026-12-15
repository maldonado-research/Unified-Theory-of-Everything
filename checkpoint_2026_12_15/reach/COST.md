# Minimum change of the mean required to hide a pattern

Fix the quiet marker data of [the tidal comparison](TIDES.md) on a round initial sphere. The angle-dependent cubic signal can be changed by the free trace-free tidal data $A$. We ask how much the **mean** cubic coefficient of the local expansion must fall to produce a specified change in contrast. For the small even targets of that comparison, its analytic solution is the **unique global minimizer**, including among tensors without axial symmetry.

All averages use initial physical volume divided by its total. By (1) and (2) of [TIDES.md](TIDES.md), if $c=c_3(0)-c_3(A)$ is the desired correction, the admissibility equation and the loss of mean cubic coefficient are
$$
 D_iD_j A^{ij}+|A|^2-\langle |A|^2\rangle=18c,\qquad
 L(A)=\langle |A|^2\rangle/18.                                                   \tag{1}
$$
In particular, taking $c=c_3(0)$ would remove the contrast completely at this order. We vary only the gravitational shape with the initial material, metric, expansion and zero shear held fixed. This loss is a change of a Taylor coefficient in model units, with no interpretation as energy dissipation.

## A positive weight and an exact identity

Let $x=\cos\chi$ and $A_*=(D^2\psi)_{\rm TF}$ be the analytic solution of the even problem with $y(x)=\psi''(x)$ and $\|y\|_\infty\le r<1/2$. The smallness condition in [the iteration](TIDES.md) implies this bound since $4MC_0r<1$, $M>1/3$ and $C_0>4$. Solve on $[-1,1]$
$$
 w''+2yw=0,\qquad w(0)=1,\qquad w'(0)=0.
$$
The integral equation gives $\|w-1\|_\infty\le r\|w\|_\infty\le r/(1-r)<1$. The Hessian of $x$ is pure trace, so the positive weight satisfies
$$
 (D^2 w)_{\rm TF}=-2w A_*.
$$
For any other twice differentiable symmetric trace-free tensor with the same correction $c$, subtract the two versions of (1), multiply by $w$, average over the sphere, and integrate the double divergence twice by parts. With $B=A-A_*$ this gives
$$
 \boxed{18\big(L(A)-L(A_*)\big)\langle w\rangle
 =\langle -2w A_*:B+w(|A|^2-|A_*|^2)\rangle
 =\langle w|B|^2\rangle.}                                                       \tag{2}
$$
Thus only $A_*$ attains the minimum. This uniqueness concerns the initial tensor. It leaves higher time derivatives of the shape undetermined.

## Bounds that do not require solving for the optimum

For the zonal harmonic $Y_\ell$ of [the pole comparison](TIDES.md), put $\lambda=\ell(\ell+2)$ and
$$
 m=|\langle Y_\ell c\rangle|,\qquad
 d=\frac1{18}\langle |(D^2Y_\ell)_{\rm TF}|^2\rangle
   =\frac{\lambda(\lambda-3)}{27a^4(\ell+1)^2},\qquad \ell\ge1.
$$
Use $|Y_\ell|\le1$ and the Cauchy–Schwarz inequality in (1) to obtain
$$
 m\le L+\sqrt{dL},\qquad
 L\ge\frac{(\sqrt{d+4m}-\sqrt d)^2}{4}.                                       \tag{3}
$$
For the dipole $d=0$ the entire bound comes from the quadratic term.

**Degree two example.** For $c=sY_2$ let $m=|s|/9$, $d=40/(243a^4)$ and $L_{\rm lin}=m^2/d$. Ignoring the squared tensor term gives the constant solution $y_0=27a^4sY_2''/40=9a^4s/5$ in the radial iteration. The resulting loss is $L_{\rm lin}$ since $\langle(1-x^2)^2\rangle=5/8$. For the $10^{-4}$ marker example in [TIDES.md](TIDES.md), $|s|<1.3\times10^{-6}$, $|y_0|<0.001$ and $m/d<0.0004$.

Use the same analytic norm and write the fixed point as $y=y_0-T([(1-x^2)^2 y^2])$. The ball of radius $r_1=1.005|y_0|$ is invariant since $|y_0|+2MC_0 r_1^2\le r_1$. Its Lipschitz bound $4MC_0r_1$ is below one. It follows from (3) and the radial squared norm that
$$
 \frac{L_{\rm lin}}{(1+m/d)^2}\le L(A_*)\le 1.005^2 L_{\rm lin}.
$$
The upper and lower estimates differ by less than 1.1% of the lower when $s\ne0$. At the limiting marker radius $a_*$, using the central $T=6$ spectrum with 16,384 modes, $L_{\rm lin}$ is approximately $4.49\times10^{-11}$. This illustrates the precision one might need to distinguish the means even with the other initial data known.

[The checker](check_cost.py) verifies the algebra, bounds and numerical scale. The calculation addresses the leading coefficient only. It imposes no restriction on the tidal tensor from a retarded launch.
