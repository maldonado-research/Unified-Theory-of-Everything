# A reversible boundary action on a moving spherical wall

Can an incident wave drive the scalar without producing an outgoing amplitude in its own channel? The [HDblast boundary example](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/mechanics.md) does this with a gyrator. Here a second wall mode provides a time-reversed partner. The cancellation holds for a specific preparation. **The total flux traveling back into the bulk can still be large.**

## When a second mode is necessary

At a fixed time-reversal invariant background take real, instantaneous, flux-normalized wave amplitudes $\mathbf j,\mathbf r$ and wall velocities $\mathbf u$. Assume an affine linear law in these variables, with no energy stored at the junction beyond the wall modes,

$$
\mathbf r=\mathsf C\mathbf j+\mathsf D\mathbf u,\qquad
\mathbf u^T\mathbf F=\|\mathbf j\|^2-\|\mathbf r\|^2.
$$

At rest, $\mathsf C^T\mathsf C=I$. For time-even wave coordinates, reversal sends $(\mathbf j,\mathbf r,\mathbf u)$ to $(-\mathbf r,-\mathbf j,-U\mathbf u)$ with $U$ an orthogonal involution on wall coordinates. Substitution for arbitrary inputs gives

$$
\mathsf C^2=I,\qquad \mathsf C=\mathsf C^T,\qquad
\mathsf C\mathsf D=-\mathsf D U .
$$

For one even wall mode write $\mathsf D=d\ne0$, $\mathbf u=u$, $\mathbf j=je$ with $e$ the source unit vector. Then $\mathsf C d=-d$ and the power is $2ju\,e^Td-u^2\|d\|^2$. Completing the square and projecting $e$ onto the negative eigenspace with $P_-=(I-\mathsf C)/2$ gives

$$
\max_u \frac{uF}{j^2}
=\frac{(e^Td)^2}{\|d\|^2}
\le\|P_-e\|^2=\frac{1-\mathsf C_{AA}}2,\qquad j\ne0,\quad \mathsf C_{AA}=e^T\mathsf C e .
$$

Zero direct reflection gives a sharp one-half ceiling. For example $\mathsf C=I-2nn^T$, $n=(1,1)^T/\sqrt2$, $e=(1,0)^T$ and $d$ parallel to $n$ attain it. Zero **total** return for every $j,u$ also requires $e^Td=0$, eliminating the drive. These statements concern instantaneous power in this class of junctions. Cancellation along one tuned history has weaker requirements.

For a unit active direction $v$, reproducing power $2bju-b^2u^2$ for $\mathbf u=uv$ forces $\mathsf Dv=-b\mathsf C e$ by equality in Cauchy–Schwarz. If $b\ne0$ and $\mathsf C_{AA}=0$, reversal then requires $\mathsf D Uv=b e$, orthogonal to $\mathsf Dv$. Hence $\operatorname{rank}\mathsf D\ge2$. A partner with opposite time parity in the eigenbasis of $U$ permits this rank. The argument assumes the same junction under reversal and arbitrary $j,u$ in the active direction. It does not cover a reversed bias, a source exchanged with another port, or additional memory.

## Flat limit and time reversal

Take unit-impedance half-lines $W,w$ on $x\ge0$, each with density $(\dot W^2-W_x^2)/2$ or its counterpart for $w$. Give two endpoint coordinates $\phi,\psi$ canonical kinetic terms and the same potential $V$. Write

$$
S=\frac{B(\phi)+B(\psi)}{\sqrt2},\qquad
D=\frac{B(\phi)-B(\psi)}{\sqrt2},\qquad b=B'.
$$

Add $\ell(W-S)+D\dot w$ to the endpoint Lagrangian. Variation gives $W=S$, $\ell=-W_x$ and $w_x=\dot D$. The forces on $z=\phi,\psi$ are $S_{,z}W_x+D_{,z}\dot w$.

Under time reversal the half-line coordinates and multiplier are even, while $\phi$ and $\psi$ exchange. Thus $S$ is even and $D$ odd, making $D\dot w$ even. Equivalently $(\phi+\psi)/\sqrt2$ is even and $(\phi-\psi)/\sqrt2$ odd. No parity of $V$ or $B$ as functions of one variable is required. The wave ports defined below are each preserved under reversal, with incoming and outgoing derivatives interchanged and negated. The state of the partner matters.

## Why the volume factor matters

Let the wall have radius $a(\tau)$, $q=a^3$ and $\theta=\dot q/q$. Dots denote proper time derivatives. Using two conventional radial scalars and multiplying the flat interaction by $q$ gives $w_x=\dot D+\theta D$. Adding $k\dot q D w$ to that interaction leaves $(1-k)\theta D$ in this condition and adds $k\theta D_{,z}w$ to the wall force. No constant $k$ repairs both for general histories. This tests one family of interactions.

Instead, in five dimensions use an ordinary scalar $W$ and a three-form potential $C$ with $H=dC$. On one side of the wall take the bulk matter action and wall action

$$
I_{\rm bulk}=-\frac12\int_M (dW\wedge *dW+H\wedge *H),
$$

$$
I_{\Sigma}=\int_{\Sigma}d{\rm vol}_{\gamma}
\left[-\frac12\sum_{z=\phi,\psi}\gamma^{ij}\partial_i z\partial_j z
-V(\phi)-V(\psi)+V(\psi_*)+\ell(W-S)\right]
+\int_{\Sigma} D\,\iota^*H .
$$

Here $\gamma$ is the induced metric and $\iota$ the wall embedding. Choose a stationary point $V'(\psi_*)=0$. The constant keeps the prepared partner's vacuum energy zero. We vary matter on a prescribed geometry and embedding. Time reversal also reverses the geometry's history.

Use signature $(-++++)$ and spherical metric $g_2+r^2d\Omega_3^2$. At the wall let $T$ be the future unit tangent and $X$ the unit normal **into** the chosen bulk, so the outward normal of $M$ is $-X$. Subscript $x$ denotes $X$ differentiation. Orient the bulk by the coframe dual to $(T,X)$ followed by the positive unit-sphere volume form $\omega_3$, giving wall orientation $d\tau\wedge\omega_3$. Set $C=w\,\omega_3$ with $w$ even under time reversal. In spherical symmetry, per unit solid angle,

$$
I_{\rm bulk}=-\tfrac12\int d{\rm vol}_{g_2}
\left[r^3(\nabla W)^2+r^{-3}(\nabla w)^2\right],
\qquad
\int_{\Sigma}D\,\iota^*H\ \longrightarrow\ \int D\dot w\,d\tau .
$$

Raising the three angular indices gives $r^{-6}$ against the volume factor $r^3$. The pullback coupling is gauge invariant and independent of the metric. The multiplier's direct metric variation vanishes on the constraint. Neither fact removes the bulk stress or the dependence on the embedding.

## Boundary variation and power

The bulk boundary variation per unit solid angle and proper time is $qW_x\delta W+q^{-1}w_x\delta w$. The wall gives $q\ell\delta W-\dot D\delta w$ in these fields. Consequently

$$
W=S,\qquad \ell=-W_x,\qquad w_x/q=\dot D,\qquad
\ddot z+\theta\dot z+V'(z)=S_{,z}W_x+D_{,z}\dot w/q.
$$

Define local incoming and outgoing derivatives by

$$
(j_-,r_-)=\tfrac12(\dot W+W_x,\dot W-W_x),\qquad
(j_+,r_+)=\tfrac1{2q}(\dot w+w_x,\dot w-w_x).
$$

Use $(j_-,j_+)=(j-h,j+h)/\sqrt2$ and $(r_-,r_+)=(r_A-r_Y,r_A+r_Y)/\sqrt2$. These are local orthogonal combinations of flux amplitudes. Then $r_-=\dot S-j_-$ and $r_+=j_+-\dot D$. Writing $f_z=b(z)\dot z$ yields

$$
r_A=h+f_\psi,\qquad r_Y=j-f_\phi,
$$

$$
\ddot\phi+\theta\dot\phi+V'(\phi)=2b(\phi)j-b(\phi)^2\dot\phi,
\qquad
\ddot\psi+\theta\dot\psi+V'(\psi)=-2b(\psi)h-b(\psi)^2\dot\psi .
$$

At fixed velocities the direct scattering matrix swaps the ports. When $h=0$ and $\psi=\psi_*,\dot\psi=0$ initially, uniqueness for smooth coefficients keeps $r_A=0$ for any drive $j$. A moving partner can radiate into $A$. Reversal exchanges which mode is prepared. Setting $q=1$ and $\theta=0$ reproduces the flat endpoint equations.

For wall energy density $\rho=(\dot\phi^2+\dot\psi^2)/2+V(\phi)+V(\psi)-V(\psi_*)$ and pressure $p=\dot\phi^2+\dot\psi^2-\rho$, the flux into the wall is

$$
\mathcal T(T,X)=\dot W W_x+\dot w w_x/q^2
=j^2+h^2-r_A^2-r_Y^2
=\dot\rho+\theta(\rho+p).
$$

Indeed the bulk energy current $J^a=-\mathcal T^a{}_b T^b$ has $J\cdot(-X)=\mathcal T(T,X)$. The proper volume power balance is $d(q\rho)/d\tau+p\dot q=q\mathcal T(T,X)$.

## Where the missed energy goes

In a source-free bulk patch $d{*H}=0$ gives a local dual scalar $dZ=*H$, with $\dot Z=w_x/q$ and $Z_x=\dot w/q$. Its stress equals that of the four-form field strength. Its incoming derivative is $j_+$ and its outgoing derivative is $-r_+$. The dual fields $P=(W+Z)/\sqrt2$ and $Q=(Z-W)/\sqrt2$ have boundary values $B(\phi)$ and $-B(\psi)$ up to constants. Their incoming amplitudes are $(j,h)$ and their outgoing amplitudes $(-r_Y,-r_A)$. Thus the active dual scalar can carry the entire mismatch back into the same bulk.

The radial momentum flux is

$$
\mathcal T(X,X)=j^2+h^2+r_A^2+r_Y^2.
$$

For a prepared partner with $h=0$ and instantaneously $\dot\phi=0$, the net energy flux vanishes while the normal pressure is $2j^2$. Zero return in port $A$ therefore cannot justify a one-way gravitating flux or conversion to radiation confined on the wall. A model must still specify how the input mixture is prepared, where outgoing energy propagates, and how normal momentum enters the junction conditions. No separate friction, thermalization or gravitational evolution is included here.

## Reproducibility

Run `python check_ports.py` with SymPy installed. The [symbolic checks](check_ports.py) cover the square and Gram identities, a family saturating the bound, the rank-two example, the boundary outputs and forces, and time reversal. They also contract the four-form components in an orthonormal frame and compare the full stress tensor with the local dual scalar. The general dimension argument and the matter variation above are analytic.
