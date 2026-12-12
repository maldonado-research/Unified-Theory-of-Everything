# A local alternative with a finite characteristic speed

The [outgoing continuum calculation](FRONT.md) supplies an obstruction and a target for a different model. We want to keep the response to slowly varying expansion and scalar motion around a resting state while avoiding an instantaneous dependence of pressure on the expansion rate. The following nonlinear equations give one construction. **They replace the two internal lines after the external pulse.** They have no mirror and no mechanism for an exterior echo. We have not derived them from the earlier action.

## Response to be matched

Use the [same notation](EQUATIONS.md) with fixed $A$. In particular $d=D-g$, $Y=D-B(\phi)$, $C=(B(\phi)-g+d)/2$ and $b=B'(\phi)$. Write

$$
G=\tfrac12 b Y-g'(A+Y)+M/2,\qquad T=G-bC,\qquad L=-G-bC .
$$

Call $\theta=\nabla_\mu U^\mu$ and $u=\mathcal D\phi$ the two rates. At fixed state the old law for pressure $p$ and scalar force $F$ is

$$
\begin{pmatrix}r/3-p\\-F\end{pmatrix}
=\underbrace{\begin{pmatrix} C^2 & bC-G\\ bC+G & 1+b^2\end{pmatrix}}_{\mathsf D}
\begin{pmatrix}\theta\\u\end{pmatrix}.
$$

The power going into the internal energy, in addition to radiation dilution, is $(C\theta+bu)^2+u^2$. The antisymmetric part affects both equations even though it cancels from this power. Delaying only the $C^2\theta$ contribution can leave a problem with the mixed terms. For example a direct reversible scalar coupling $G$ in a frozen system with a positive effective modulus $\mathcal B_\infty$ can give the principal polynomial $(\mathcal B_\infty-Kz)(1-z)-G^2z$ for squared speed $z$. Its value at one is negative when $G\ne0$. See [the static example](TUBE.md).

## Three response coordinates

Use dimensionless variables throughout. Set
$$
h=(C,G,0)^T,\quad q=(b,0,1)^T,\quad
R=\begin{pmatrix}1&0&0\\0&1&1\\0&-1&0\end{pmatrix}.
$$

In this note $q$ is a coupling vector and $\ell$ is a pressure vector. Neither denotes volume or angular order. Introduce a state $x\in\mathbb R^3$ with stored energy $|x|^2/2$. The total material energy density is $r>0$, including this storage, and the free part is $\rho=r-|x|^2/2\ge0$. At fixed $\phi,A$ set $J=d\partial_D+(M/2)\partial_M$ and choose

$$
\begin{aligned}
N^2&=\delta^2+|h|^2+|d h_{,D}|^2+|(M/2)h_{,M}|^2,\\
f&=\epsilon\sqrt r/N,\qquad \ell=f h,\qquad
\epsilon=1/32,\quad\delta=10^{-3}.
\end{aligned}
$$

These constants are chosen for a useful margin in the characteristic test. The proof works for any positive $\delta$ and $0<\epsilon\le 1/32$. No observation supplied them. We keep the earlier equations for $D,M$ as memory variables. The complete material laws on the prescribed wall are
$$
\begin{aligned}
p&=r/3-\ell\cdot x,\qquad K=r+p,\qquad F=-f q\cdot x,\\
\mathcal D x&=\ell\theta+f q\,u-f^2 R x-\tfrac23\theta x,\\
\mathcal D D&=-\theta d,\qquad \mathcal D M=u-\theta M/2,\\
\nabla_\mu(K U^\mu U_\nu+p\,\delta^\mu_\nu)&=F\partial_\nu\phi,\qquad
\Box\phi-V'=-F .
\end{aligned}
$$

Here $U$ is a unit future timelike velocity, $\mathcal D=U^\mu\nabla_\mu$, and the metric signature is $(-+++)$. The scalar has the canonical action. In homogeneous proper time it obeys $\dot u=F-3Hu-V'$. A conserved number density, if included, is simply transported.

## Energy and the slow response

The canonical scalar and material stress divergences cancel. Projection along $U$ gives $\mathcal D r=-K\theta-Fu$. Taking the inner product of the $x$ equation with $x$ and subtracting gives

$$
\boxed{\mathcal D\rho+\tfrac43\theta\rho=f^2(x_1^2+x_2^2)\ge0.}
$$

The allowed energy domain is invariant while smooth solutions exist. For bounded rates and field coefficients, $|(\mathcal D r)/r|$ stays bounded since $\delta>0$ and $|x|\le\sqrt{2r}$. This statement excludes initial vacuum. See the [finite perturbation estimate](STATIC.md) for the extra control on a static wall.

Linearize the input and output law about $x=0$, $\theta=u=0$ and freeze the state coefficients. With $P=(h\ q)$ the transfer matrix at Laplace variable $s$ is
$$
f^2P^T(sI+f^2R)^{-1}P .
$$
The eigenvalues of $R$ are $1,(1\pm i\sqrt3)/2$. At zero frequency the matrix is exactly $P^T R^{-1}P=\mathsf D$. At high frequency it tends to zero. In particular the static coefficient of friction and the two cross responses are retained. This is a constitutive comparison at fixed state. The rates in a real history need not be small compared with $f^2$. Indeed $|p/r-1/3|\le\sqrt2/32$, which rules out the earlier negative material pressure at the unshifted limiting state. Equality of low-frequency coefficients does not give equality of the histories.

There is a restricted minimality statement. Consider real realizations with no direct term, input matrix $P$, transpose output, identity storage metric and an invertible relaxation matrix whose symmetric part $R_s$ is positive semidefinite with fixed rank. The symmetric part of $P^TR^{-1}P$ equals $P^TR^{-T}R_sR^{-1}P$. At $C\ne0$ the target symmetric part has rank two. At $C=0,G\ne0$ the first input column must be nonzero to produce the cross response, but its image under $R^{-1}$ lies in the kernel of $R_s$. Thus covering both types of state requires at least three coordinates in this class. Different input and output maps, direct terms or rank-changing dissipation need a different argument.

## Why the material cone stays within the light cone

Work in a local orthonormal rest frame on a smooth branch. Treat the scalar and its spacetime derivatives as first-order wave variables. The terms involving $u$ and $\partial_\nu\phi$ in the material equations then have no derivatives of these wave variables. Use the gradient constraint in $\nabla p$ for the same reason. The scalar principal part is the metric wave operator.

Let $\mathcal Y=(r,D,M,x)$ and $a_c=(K,d,M/2,-\ell+2x/3)$, with all pressure derivatives holding $\phi,A$ fixed. The material principal system for perturbations is

$$
\partial_t\delta\mathcal Y+a_c\operatorname{div}v=0,\qquad
K\partial_t v+\nabla(p_{\mathcal Y}\delta\mathcal Y)=0 .
$$

Define the effective modulus $\mathcal B=p_{\mathcal Y}a_c=K p_r+Jp+p_x\cdot(2x/3-\ell)$. The squared compressional speed is $c_m^2=\mathcal B/K$. This modulus includes the response states, unlike a partial derivative at fixed endpoints. Put $s_1=\ell\cdot x/r$, $t_1=(J\ell)\cdot x/r$. Since $p_r=1/3-s_1/2$,

$$
K/r=4/3-s_1,\qquad
\mathcal B/r=4/9-5s_1/3+s_1^2/2+|\ell|^2/r-t_1 .
$$

To bound the last term take the concatenated vector $V=(\delta,h,v_1,v_2)$ with $v_1=d h_{,D}$ and $v_2=(M/2)h_{,M}$. Its length is $N$. At fixed field $h$ is affine in $D,M$, hence $JV=(0,v_1+v_2,v_1,v_2/2)$ and $|JV|\le\sqrt3 N$. Differentiating $V/N$ projects $JV/N$ orthogonally to $V$. This yields $|\ell|\le\epsilon\sqrt r$, $|J\ell|\le\sqrt3\,\epsilon\sqrt r$ and

$$
|s_1|\le\sqrt2\,\epsilon,\qquad |t_1|\le\sqrt6\,\epsilon .
$$

Substitution gives $0.29<\mathcal B/r<0.60$, $K>0$ and the conservative bounds
$$
\boxed{0.20<c_m^2<0.47}
$$
in units where the wall light speed is one. These are bounds on the **squared** material speed. The transverse and advected characteristics are at rest in this frame.

For a direct symmetrizer put $\pi=p_{\mathcal Y}\delta\mathcal Y$ and $z=\delta\mathcal Y-a_c\pi/\mathcal B$. At principal order $\partial_t\pi=-\mathcal B\operatorname{div}v$, $\partial_t z=0$. The positive quadratic form $\pi^2/\mathcal B+K|v|^2+|z|^2$ symmetrizes the principal system. This yields local symmetric hyperbolicity on smooth branches in the physical domain, with a common time direction for material and canonical waves. It does not rule out shocks, imply global existence or establish gravitational stability. At the two knots of the earlier cubic switch, $g'$ is continuous but its derivative jumps. The characteristic statement is one-sided there. The homogeneous integrations use continuous matching. The analysis does not supply a theorem for arbitrary moving interfaces.

[Algebra and rational checks](check_response.py) · [Conditional background tests](TESTS.md)
