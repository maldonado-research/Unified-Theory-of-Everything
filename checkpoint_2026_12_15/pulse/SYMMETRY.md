# Can the two-mode source supply angular structure?

The [donor angle](../../checkpoint_2026_12_12/drive/GEOMETRY.md) sets the initial mixture of two **temporal** oscillators. It is one number for the entire source. The [incident amplitude](../../checkpoint_2026_12_12/coherent/MODEL.md) and the homogeneous clocks have no spatial angular argument. A constant on the sphere projects to zero against every nonconstant harmonic by integrating its Laplacian. Switching, nonlinear products and memory of uniform histories preserve this property. The [writer](../../checkpoint_2026_12_12/autonomous/WRITE.md) even makes the response insensitive to the sign of the input at fixed state. A unique smooth solution of rotationally invariant dynamics with completely invariant data would retain the symmetry. This statement alone does not prove uniqueness through first light.

## Angular mass in an outgoing metric

Use $G_{AB}-6g_{AB}=6T_{AB}$ in [model units](../../checkpoint_2026_12_12/first_echo/GRAVITY.md). Write
$$
 ds^2=-F\,dU^2-2\,dU\,dr+r^2 h_{ij}dx^idx^j,\quad h=P^{-2}\gamma,\quad
 b=\partial_U\log P,\quad F=1+r^2-\mu/r^2-2rb .
$$
Here $\gamma$ is the unit three-sphere metric, $n(x)\in S^3\subset\mathbb R^4$ and $P=c(U)+d(U)\cdot n$ with $c>0$, $c^2-|d|^2=1$. Thus $h$ has curvature one. $D,\Delta$ refer to $h$ at fixed retarded time $U$. Assume smooth functions on each open segment. When $\mu=\mu(U)$ these are positive-curvature Robinson–Trautman pure radiation solutions in five dimensions with expanding, twist-free, shear-free rays. See [Podolský and Ortaggio, Eqs. (23)–(30), (34)–(39)](https://arxiv.org/pdf/gr-qc/0605136v1) and [Podolský, Eqs. (44)–(51)](https://arxiv.org/pdf/1006.1583v2), with $2m=\mu$ in the latter. The curvature choice fixes a time rescaling.

Allow $\mu=\mu(U,x)$ in this metric. Ricci contraction gives as the only potentially nonzero stress components
$$
 T_{UU}=\frac{4\mu b-\partial_U\mu}{4r^3}-\frac{\Delta\mu}{12r^4},
 \qquad T_{Ui}=\frac{D_i\mu}{12r^3}.
$$
The stress is trace free. If $D\mu\ne0$, consider a null vector with $W^U=1$, $W^i=-sD^i\mu$, $W^r=(r^2s^2|D\mu|^2-F)/2$. The contraction is $T_{UU}-s|D\mu|^2/(6r^3)$ and is negative for sufficiently large positive $s$. Thus this exact change violates the null energy condition. A first-order treatment of tilted dust could miss the obstruction since the omitted angular stress starts at second order. More general metric and stress perturbations remain possible.

## A moving receiver restricts even the dipole

Now take $\mu=\mu(U)>0$. At a fixed cut rotate axes so $d=(\sinh\lambda,0,0,0)$ and $c=\cosh\lambda$. The map $N_1=(c n_1+\sinh\lambda)/P$, $N_\perp=n_\perp/P$ identifies $h$ with the ordinary round metric. Since $1/P=c-N_1\sinh\lambda$ and $n_1/P=cN_1-\sinh\lambda$, every affine function of $n$ divided by $P$ is affine in $N$ and conversely. Differentiate at fixed $x$ before changing coordinates. Then $b=P_{,U}/P=w\cdot N$ has zero constant term because $cc'=d\cdot d'$. Positive energy requires $4\mu |w|\le-\mu'$. A bulk dipole is possible in this class.

On an open interval of nonzero emission let the timelike receiver be a smooth graph $r=a(U,x)>0$ over outgoing cuts. Assume reflection symmetry, perfect-fluid stress plus tension and the [comoving loading law](../../checkpoint_2026_12_13/bath/ACTION.md). The original receiver has this stress while the field is at rest. Set
$$
 L^2=F+2a_U+|Da|^2/a^2,\qquad
 \nu=(-a_U\,dU+dr-a_i dx^i)/L,\qquad a_i=D_i a.
$$
Take $L>0$ and the outward normal $\nu$. The induced metric has $q_{Ui}=-a_i$, $q_{ij}=a^2 h_{ij}$. The incident force is proportional to the pullback of $-dU$. Comoving loading therefore requires the fluid velocity covector $-L\,dU$, including isolated zeros of the nonnegative flux by continuity. The outward Israel equation $K^a{}_b=3S^a{}_b-\delta^a_b\,{\rm tr}\,S$ gives $K_{ij}=k_s q_{ij}$ and $K_{Ui}=k_s q_{Ui}$ for a common $k_s$.

The spatial pullback gives
$$
 LK_{ij}=-D_iD_j a+2a_i a_j/a+a(F+a_U+ab)h_{ij}.
$$
Hence $y=1/a$ has zero trace-free Hessian. Commuting derivatives with $\mathrm{Ric}(h)=2h$ gives $D_i(\Delta y+3y)=0$. Thus $y=A+B\cdot N$ and $D_i D_j a=C h_{ij}+2a_i a_j/a$. The mixed equation uses
$$
\begin{aligned}
 L k_s&=(F+a_U+ab)/a-C/a^2,\\
 L K_{Ui}&=-a_{Ui}-F_{,i}/2-F_{,r}a_i/2-ba_i+a_Ua_i/a,\\
 K_{Ui}+a_i k_s&=-D_iL+La_i/a .
\end{aligned}
$$
Here $F_{,i}$ holds $r$ fixed. Differentiate $L$ using the Hessian condition for the last line. Consequently $L/a$ is constant on each cut, yet
$$
 (L/a)^2=1+y^2+|Dy|^2-2(Py)_{,U}/P-\mu y^4 .
$$
All terms except the last are at most affine in $N$. Indeed $y^2+|Dy|^2=A^2+|B|^2+2AB\cdot N$ and $Py$ is affine in the fixed coordinates $n$. For $B\ne0$ the quartic term cannot be affine, as is seen by averaging at fixed $B\cdot N$. Thus $B=0$. With $a$ constant on each cut, the same identity forces $b=0$ because its mean is zero. This excludes a genuine dipole in the matched geometry.

The restriction concerns these aligned rays and this loading law. A different velocity-dependent force, anisotropic surface stress, shear in the rays or free gravitational data needs a new calculation. The [receiver example](MARKER.md) keeps spherical illumination and changes an internal marker.
