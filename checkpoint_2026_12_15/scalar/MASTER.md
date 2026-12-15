# A regular evolution system for a scalar gravitational wave and a moving receiver

**Result.** For each fixed $\ell\ge2$ one can evolve the scalar master wave and the perturbations of the material together across the turn on a characteristic triangle in the vacuum annulus. The gravitational input is data along one light ray. The normal derivative at the wall is fixed by a density constraint at the starting corner and a momentum equation thereafter. A change of wall time coordinate removes the second time derivative of the master field from the material equations. No division by the expansion rate or the derivative of the density is needed.

The construction uses the [junction calculation](JUNCTION.md), the [material equations](MATERIAL.md) and the [Kodama–Ishibashi reconstruction](BULK_TEST.md). The result is local to a vacuum triangle with no other interface. It gives a bound for each angular degree. No bound uniform in degree or global condition on the donor is assumed.

## From the wave to density and momentum

Use the static orbit metric $-f\,dT^2+dr^2/f$, $x=\mu/r^2$, $f=1+r^2-x$. Let
$$
k^2=\ell(\ell+2),\quad q=k^2-3+6x,\quad
g=r^{3/2}q,\quad G=rg'/g,\quad L=\frac1{2rq},\quad D=\frac{q}{3r^2}-\frac{f'}{2r}.
$$
Here primes are radial, $g$ rescales the master field and $D$ is a coefficient. Set $\Omega=g\Phi$ and use the [wave potential](BULK_TEST.md) $V$ including the mass terms. With covariant derivatives on the orbit metric,
$$
\begin{aligned}
\Box\Phi&=(V/f)\Phi,\qquad T_r=\nabla r\cdot\nabla\Omega/r,\\
\Box\Omega&=2G T_r+U\Omega,\qquad
U=V/f+f[g''/g-2(g'/g)^2]+f'g'/g,\\
(G-1)D-rD'-U/2&=q/(3r^2).
\end{aligned} \tag{1}
$$
The last identity follows by substitution. Write $F$ for the angular metric potential and $F_{ab}$ for the orbit perturbation in bulk longitudinal gauge. The reconstruction is
$$
F=L(D\Omega+T_r),\qquad F_{ab}+F g_{ab}=2L(\nabla_a\nabla_b\Omega-g_{ab}\Box\Omega/2).
$$

At $r=a(t)$ let a dot be the background proper time derivative and $n$ the inward unit normal. Use
$$
\beta=n(r)/a=-(1+e),\quad h=e+p,\quad\alpha=\beta+3h,\quad
Y=\Omega|_a,\quad w=\dot Y,\quad z=n(\Omega)|_a.
$$
Here $Y$ is a time coefficient, with the harmonic suppressed. We have $\dot\beta=3Hh$, $T_r=-Hw+\beta z$. The two Hessian entries in the wall frame are $P=\dot w-\alpha z$ and $S=\dot z-\alpha w$ for the time-time and time-normal slots. The normal-normal slot is $P+\Box\Omega$. Thus the original longitudinal potentials satisfy
$$
\Psi=-F,\quad B=2LS,\quad
A=-F/2-L(P+\Box\Omega/2),\quad
C=-F/2+L(P+\Box\Omega/2).
$$
Use $\nabla_a\nabla_b r=f' g_{ab}/2$ to obtain
$$
n(T_r)=f'z/(2a)-\beta T_r-H S+\beta(P+\Box\Omega).
$$
In $\delta e=-n(F)+\beta C-HB$ the $P$ terms cancel. The $T_r$ terms cancel using (1), and $J=-B/6$ gives
$$
\boxed{z=\beta Y-6a^3(\delta e-3HJ),\qquad
       \dot z=\alpha w-6a q J.} \tag{2}
$$
This density condition reduces to the [known zero-mass relation](SOURCES.md) with its master field rescaled by $k^2-3$. The potential and reconstruction retain the nonzero mass throughout. The temporal Israel equation follows from the spatial and momentum conditions, the vacuum normal-angular equation and momentum conservation. In fact, add a residual to $\delta K^t{}_t=2\delta e+3\delta p$ in [the junction equations](JUNCTION.md). The normal-angular equation then sets that residual to $-3(\dot J+3HJ+\delta p+hA)=0$.

## Remove the second derivative from the matter input

Change the wall time coordinate by the first-order scalar shift $\mathcal T=-Lw$. Use bars for the new variables. The shift in the induced metric is $B_4=\mathcal T$, $\bar J=J+h\mathcal T$, $\bar\Psi=\Psi+H\mathcal T$, $\bar A=A-\dot{\mathcal T}$. This reparametrizes the induced fields. The bulk computation above remains in its original gauge. Since $\dot L=(1/2-G)HL$,
$$
\begin{aligned}
\dot z&=\beta w-6a q\bar J,\\
\bar\Psi&=-L(DY+\beta z),\\
\bar A&=L\left[-(D+U)Y/2+(\alpha-(G+1/2)\beta)z+Hw\right],\\
\dot{\bar\Psi}+H\bar A-\kappa^2 B_4/3&=HY/(6a^3)+3\beta\bar J,\qquad\kappa^2=k^2/a^2 .
\end{aligned} \tag{3}
$$
The last line follows by differentiation using $\beta^2-H^2=f/a^2$. Together these are algebraic inputs to the [matter system](MATERIAL.md) given the state and $w$.

Put $\Delta=\delta\bar e-3H\bar J=\delta e-3HJ$. Conservation gives
$$
\dot\Delta+3H\Delta
=3h(\dot{\bar\Psi}+H\bar A-\kappa^2 B_4/3)+(\kappa^2-3\dot H)\bar J .
$$
Since $\dot H=(1-2x)/a^2+3\beta h$, (3) implies
$$
\frac{d}{dt}\big[z-\beta Y+6a^3\Delta\big]=0.
$$
The density relation is therefore a corner condition. Enforcing it independently at every step would hide a useful error diagnostic. The [symbolic checker](check_master.py) verifies these cancellations and rejects reversed signs and omitted terms. The distinct [bulk test](BULK_TEST.md) checks the vacuum field equations.

## Characteristic evolution and estimate

Let $x_*$ be the tortoise coordinate with $dx_*/dr=1/f$. Label points by $s,t$ using
$$
T-x_*=U_w(s),\qquad T+x_*=V_w(t),
$$
where the right sides are the null coordinates of the wall at the indicated proper times. Their derivatives are $1/[a(-\beta+H)]$ and $1/[a(-\beta-H)]$, respectively, both positive. Restrict to a compact triangle $t_0\le t\le s\le t_1$ entirely within the static vacuum region, allowing the receiving edge $s=t$. Here $n(\Phi)=\Phi_s-\Phi_t$ at the edge. Set $P_+=\Phi_s$ and $C_w=U_w'(s)V_w'(t)V(r)/4$ where the primes now differentiate the null coordinates. Then
$$
\begin{aligned}
\Phi(s,t)&=Y(t)/g(a(t))+\int_t^s P_+(\xi,t)\,d\xi,\\
\partial_t P_+(s,t)&=-C_w(s,t)\Phi(s,t),\\
w&=2g P_+(t,t)-z+G(H+\beta)Y .
\end{aligned} \tag{4}
$$
The last equation follows from differentiating the rescaling in the tangential and normal directions. Specify $P_+(s,t_0)$, $Y(t_0)$ and admissible matter data in the barred coordinates, then use (2) to initialize $z$. There is no artificial inner reflection. Data on the initial light ray are physical inputs. Even setting them to zero leaves a responding gravitational field when the wall is perturbed.

For fixed degree and a finite reservoir, write $X$ for $Y,z$ and the independent matter variables. Equations (3)–(4) have the form
$$
\dot X=M(t)X+b(t)P_+(t,t).
$$
All coefficients are continuous and bounded on the stated compact region of the smooth positive-density branch. The closure also works for the finite-dimensional exponential response used in [the numerical test](NUMERICS.md). Integrate the two evolution equations in $t$. In the joint supremum norm for $X,P_+$, the difference of successive iterates is bounded at time $t$ by a constant times the time integral of the preceding difference. The spatial integral costs at most $t_1-t_0$. Iteration gives factorial convergence and uniqueness. Smooth data give smooth solutions by differentiating the integral equations, with the corner value fixed as above. Use sufficiently smooth data for the reconstructed metric and its junction derivatives.

There is also a square-integral estimate. With
$$
\mathcal N(t)=|X(t)|^2+\int_t^{t_1}|P_+(s,t)|^2\,ds ,
$$
differentiation gives a negative edge term $-|P_+(t,t)|^2$. Use half of it to absorb $2 X\cdot b P_+(t,t)$. Cauchy–Schwarz in (4) bounds the remaining bulk integral by a constant times $\mathcal N$. Therefore
$$
\dot{\mathcal N}+\tfrac12 |P_+(t,t)|^2\le C_* \mathcal N .
$$
This is continuous dependence for the listed variables. A norm on a first derivative of the master field does not control every curvature component. The estimate does not bound all angular degrees at once, supply missing data from the donor or prove stability of a nonlinear cosmological bounce.
