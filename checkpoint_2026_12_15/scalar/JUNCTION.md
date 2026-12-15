# Scalar junction conditions at a moving outer shell

**Local result.** For scalar harmonics of degree at least two, a reflection-symmetric receiver with zero anisotropic stress has a regular linear boundary map at the radius minimum. In bulk longitudinal gauge its normal displacement vanishes. Both the intrinsic curvature and the local material expansion can still fluctuate. The map recovers the normal derivatives of the metric from compatible boundary data. The values and time derivatives of the induced potentials still require a gravitational solution.

## Geometry and harmonics

Keep the [inward orientation and tension units](../../checkpoint_2026_12_14/tensor/JUNCTION.md) with $\kappa_5^2\sigma=6$. Consider a neighborhood on the vacuum side of the outer shell after cutoff. Let $n$ be proper distance into one retained copy, unrelated to the number density of the material. Use background Gaussian normal coordinates
$$
ds_0^2=dn^2-N(t,n)^2 dt^2+r(t,n)^2\gamma_{ij}dy^idy^j,\qquad
N(t,0)=1,\qquad r(t,0)=a(t).
$$
These coordinates only need a local tube free of normal caustics. The background wall lies at $n=0$ and $H=\dot a/a$. Write $\alpha=N_{,n}/N$ and $\beta=r_{,n}/r$. Extrinsic curvature is the tangential projection of the covariant derivative of the inward unit normal. With $S$ the full surface stress divided by tension, reflection symmetry gives
$$
K^\mu{}_\nu=-3 S^\mu{}_\nu+S^\lambda{}_\lambda\delta^\mu{}_\nu,\quad
\alpha|_0=-1+2e+3p,\quad \beta|_0=-(1+e).
$$
Here $e,p$ exclude the tension. The symbol $\beta$ denotes a logarithmic derivative throughout this note.

On the unit three-sphere write $\widehat D^2 Y=-\lambda Y$, $\lambda=\ell(\ell+2)$ and
$$
Q^i{}_j=\widehat D^i\widehat D_jY+\tfrac{\lambda}{3}\delta^i{}_jY.
$$
Integration by parts using $\operatorname{Ric}(\gamma)=2\gamma$ gives $\int |Q|^2=\tfrac23\lambda(\lambda-3)\int Y^2$. Accordingly the trace-free equation below has content for $\ell\ge2$. The monopole and dipole require separate gauge and constraint analyses.

Use bulk scalar longitudinal gauge. Set both base-angular perturbations and the angular trace-free metric coefficient to zero. For these harmonics the scalar angular coordinate shift fixes the trace-free coefficient and the two remaining base shifts fix the two gradient terms. This gauge choice does not use $H$. Write the remaining perturbation as
$$
\delta ds^2=Y\big[-2N^2 A_b\,dt^2+2NB\,dt\,dn+2C\,dn^2
                       -2r^2\Psi_b\,\gamma_{ij}dy^idy^j\big].
$$
The background coordinates are Gaussian normal but the perturbed metric generally has $B,C\ne0$. Embed the perturbed shell at $n=\zeta(t)Y$ using the same tangential labels. In formulas for boundary values the subscript $b$ labels bulk potentials and a comma denotes differentiation before restriction to $n=0$. To first order the induced metric is
$$
ds_{\rm wall}^2=-(1+2AY)dt^2+a^2(1-2\Psi Y)\gamma_{ij}dy^idy^j,\quad
A=A_b+\alpha\zeta,\qquad \Psi=\Psi_b-\beta\zeta.
$$

## Varying the mixed curvature

At fixed $n$ the normal lapse and covariant shift are $1+CY$ and $(BY,0,0,0)$ at the wall. Use the normal derivative of the tangential metric minus twice the symmetrized derivative of the shift, divided by twice the normal lapse. Raise one index with the **perturbed** induced inverse. An additional displacement $f=\zeta Y$ contributes $f\,\partial_n K^\mu{}_\nu-D^\mu D_\nu f$, where $D$ is the background induced derivative. The result is
$$
\begin{aligned}
\delta K^t{}_t &= (A_{b,n}-\alpha C+\dot B+\alpha_{,n}\zeta+\ddot\zeta)Y,\\
\delta K^t{}_i &= (B/2+\dot\zeta-H\zeta)\widehat D_iY,\\
\delta K^i{}_j &=(-\Psi_{b,n}-\beta C+HB+\beta_{,n}\zeta+H\dot\zeta)
                  \delta^i{}_jY-\frac{\zeta}{a^2}\widehat D^i\widehat D_jY .
\end{aligned} \tag{1}
$$
For example the $HB$ term comes from the time connection in the spatial derivative of the shift. Terms proportional to the background curvature times the perturbation of the induced metric cancel upon raising the index.

Define $\delta S^t{}_t=-\delta e\,Y$, $\delta S^t{}_i=J\,\widehat D_iY$ and $\delta S^i{}_j=\delta p\,\delta^i{}_jY+\Pi Q^i{}_j$. Equation (1) gives $\zeta=3a^2\Pi$. The assumed [isotropic material](../../checkpoint_2026_12_13/bath/ACTION.md) has $\Pi=0$ to linear order about a homogeneous state. The canonical scalar has zero background spatial gradient. Thus $\zeta=0$ in this gauge. A bent embedding in another coordinate system is compatible with this result. If a matter model supplies shear, retain the displacement terms in (1).

The remaining mixed conditions become
$$
\boxed{\displaystyle B=-6J,\qquad
\Psi_{b,n}=\delta e-\beta C+HB,\qquad
A_{b,n}=2\delta e+3\delta p+\alpha C-\dot B.} \tag{2}
$$
In particular the normal derivatives need not vanish at the minimum. The time coordinate in $\dot B$ is the background proper time on the wall.

## Which equations come from the bulk?

Let $h_{ab}$ denote the base block of the metric perturbation with $Y$ removed, $a,b\in\{t,n\}$, and let $\nabla_a$ be the base derivative. The trace-free angular part of $\delta(R_{ij}+4g_{ij})$ is $-(A_b+C-\Psi_b)Q_{ij}$. Hence $C=\Psi_b-A_b$ in the vacuum tube. For the mixed base-angular equation the coefficient of $\widehat D_iY$ in $\delta R_{ai}$ is
$$
\frac{1}{2r}\nabla_b(r h^b{}_a)+2\partial_a\Psi_b
-\partial_a(A_b+C)+(\partial_a\log r)(A_b+C).
$$
Here the letter $b$ on $\Psi_b$ and $A_b$ is a label. These expressions follow by inserting the metric into $\delta R_{IJ}=\nabla_K\delta\Gamma^K{}_{IJ}-\nabla_J\delta\Gamma^K{}_{IK}$ with the five-dimensional connection. The trace-free relation reduces the mixed equation to $\nabla_b(r h^b{}_a)=-2\partial_a(r\Psi_b)$.

At $n=0$ with $\Pi=0$ the $t$ and $n$ components respectively give
$$
\begin{aligned}
0&=\dot A+\dot\Psi+H(A+\Psi)
              +\tfrac12[B_{,n}+(2\alpha+\beta)B],\\
0&=C_{,n}+\Psi_{b,n}+(\alpha+\beta)C-\alpha A+\beta\Psi
              -\tfrac12(\dot B+HB).
\end{aligned} \tag{3}
$$
Substitute $C_{,n}=\Psi_{b,n}-A_{b,n}$ and (2) into the second line. Since $\alpha-\beta=3(e+p)$ its right hand side equals $-3[\dot J+3HJ+\delta p+(e+p)A]$. Thus the normal mixed equation recovers the [material momentum balance](MATERIAL.md). It cannot furnish a second independent evolution equation for $J$.

For fixed $A,\Psi,\dot A,\dot\Psi$ and compatible $\delta e,\delta p,J,\dot J$, set $\dot B=-6\dot J$. The angular trace-free relation, the three Israel rows in order $ti,tt,ij$ and the first line of (3) solve for $(C,B,A_{b,n},\Psi_{b,n},B_{,n})$. Using left sides $A+C-\Psi$, $B/2+3J$, the temporal and spatial mixed curvature residuals in (1) and the first residual of (3), the coefficient determinant is $-1/4$. This is an algebraic check for the stated normalization. Neither $H$ nor the enthalpy enters the denominator. Reconstructing a material velocity from momentum can separately require nonzero inertia.

## Second gauge check

Under a coordinate change generated by $(T Y,Z Y,L\widehat D^iY)$ in $(t,n,y^i)$, subtract the Lie derivative of the background metric from its perturbation. The shell coordinate displacement becomes $\zeta+Z|_0$. Choose $T|_0=L|_0=0$ and $Z|_0=-\zeta$. Impose Gaussian normal gauge in the perturbed tube by integrating
$$
Z_{,n}=C,\qquad T_{,n}=(\dot Z-NB)/N^2,\qquad L_{,n}=-Z/r^2.
$$
This fixes the wall while preserving its tangential coordinates. The new temporal and spatial trace potentials before separating the Hessian are $A_b-\dot T-T\dot N/N-\alpha Z$ and $\Psi_b+T\dot r/r+\beta Z$. The spatial metric also has the term $-2r^2 L\widehat D_i\widehat D_jY$ and the time-angular component is $(N^2 T-r^2\dot L)\widehat D_iY$. At the fixed wall $K^\mu{}_\nu=q^{\mu\lambda}\partial_n q_{\lambda\nu}/2$ now gives precisely (1), including for $\zeta\ne0$.

The [checker](check_junction.py) computes the mixed curvature from the embedded surface and Christoffel symbols, compares the Gaussian normal calculation, and evaluates the trace-free angular and mixed parts of the five-dimensional Ricci variation in a stereographic chart. It keeps arbitrary angular values, gradients and Hessians at a point. It also checks the matter signs and the determinant. See the [literature comparison](SOURCES.md) for context. This calculation alone supplies neither initial data in the bulk nor the donor conditions. Regularity of this local map does not establish stability, kinetic positivity or existence of a coupled bulk solution.
