# Positive bulk energy for the scalar gravitational waves

**A positive energy density exists throughout both vacuum regions of the model, including angular degree two.** The integral changes by fluxes at the moving endpoints. The boundary terms matter for a material interface. This estimate alone does not prove stability of the two shells.

## Choice of radial derivative

Use the [scalar gravitational master equation](../scalar/BULK_TEST.md) in a static vacuum region with AdS length one. For $\ell\ge2$ put
$$
x=\mu/r^2,\qquad f=1+r^2-x>0,\qquad
m=\ell(\ell+2)-3,\qquad q=m+6x,\qquad \partial_*=f\partial_r .
$$
The master amplitude satisfies $\Phi_{TT}-\partial_*^2\Phi+V\Phi=0$. Write $\mathscr D=\partial_*+S$ and $W=V+\partial_*S-S^2$. This is the [Kodama–Ishibashi deformation](https://arxiv.org/pdf/hep-th/0308128v4), pp. 28–29, Eqs. (6.3)–(6.6). Their Eqs. (6.23)–(6.24) on p. 32, at zero charge in five dimensions, give
$$
S_{12}=\frac fr\left(\tfrac12-\frac{12x}q\right),
\qquad W_{12}=\frac{f(m+3)(m-2x)}{r^2 q}.
$$
This changes sign for $\ell=2$ in the model's exterior. For example $\mu=9.4$, $r=1.8$ give $f>0$ but $m-2x<0$.

Instead set
$$
S=f\partial_r\log\left(r^{1/2}q^{5/6}\right)
=\frac fr\left(\tfrac12-\frac{10x}q\right).
$$
The coefficient 10 removes the mixed $mx^2$ term in $r^2q^2 W/f$ before replacing $r^2 x$ by $\mu$. Substitution in [the potential](https://arxiv.org/pdf/hep-th/0305147v3), p. 8, Eqs. (3.5)–(3.8), gives
$$
A=\frac{r^2 q^2 W}{f}
=m\{m(m+3)-4\mu\}+4x\{m^2+m+11\mu+(x-2)^2-4\}.
$$
Thus for $0\le\mu\le9.402$, covering the [core and annulus](../../checkpoint_2026_12_14/tensor/PATHS.md),
$$
\boxed{W>\frac{f}{20r^2}\ell(\ell+2).}
$$
Indeed $x<4$ since for $x>0$ we have $\mu=xr^2>x(x-1)$. Now
$$
\begin{aligned}
A-\frac{q^2(m+3)}{20}
={}&m\left[\frac{19}{20}m(m+3)-4\mu\right]\\
&+x\left[\frac{17m^2}{5}-5m-\frac{188}{5}
+44\mu+4(x-2)^2+\frac95(4-x)(m+3)\right].
\end{aligned}
$$
Both brackets are positive for $m\ge5$. The factor $f$ on the right of the bound still tends to zero toward the horizon. The method is established. Priority for this particular choice of $S$ is unexamined.

## Keep the endpoint flux

For a real mode set
$$
E=\tfrac12\left(\Phi_T^2+(\mathscr D\Phi)^2+W\Phi^2\right),\qquad
J=\Phi_T\mathscr D\Phi .
$$
Expansion gives $E=E_0+\partial_*(S\Phi^2)/2$, where $E_0$ uses $\partial_*$ and $V$. Thus $\partial_T E=\partial_*J$. For an endpoint with radius $R(s)$ in its proper time, let $k=dR/ds$ be **signed**, $b=\sqrt{f+k^2}$, $dT/ds=b/f$. Its contribution to the derivative of $\int E\,dr_*$ is
$$
\frac{bJ+kE}{f}
$$
at the upper end and the negative of this at the lower end, using that end's own clock.

For a useful form free of explicit $1/f$ in the kinetic terms, let $U$ be the endpoint velocity and $N$ the normal toward increasing $r$. Use the [rescaled master field](../scalar/MASTER.md) $\Omega=g\Phi$, $g=r^{3/2}q$, and put $a_*=1-2x/q$. Define
$$
P=\frac{U(\Omega)-a_* k\Omega/R}{g},\qquad
Q=\frac{N(\Omega)-a_* b\Omega/R}{g}.
$$
Since $S-\partial_*\log g=-f a_*/R$, one has $\Phi_T=bP-kQ$ and $\mathscr D\Phi=bQ-kP$. Consequently
$$
\boxed{\frac{bJ+kE}{f}= bPQ-\tfrac{k}{2}(P^2+Q^2)
                       +\tfrac{kW}{2f}\Phi^2 .}
$$
The limit of $W/f$ is finite at positive horizon radius. Finiteness of the endpoint flux also requires regular traces. At the center of the pure AdS core the regular branch gives $\Phi=O(r^{\ell+3/2})$ and zero flux for smooth solutions, as in the [boundary comparison](SOURCES.md).

This identity treats each vacuum interval separately. The two contributions at the donor use different $f$, $b$, $\Omega$ and traces. Continuity of the induced metric does not by itself cancel these contributions. A bound on wave amplification requires the interface dynamics and receiver work. The [checker](check_energy.py) tests the potential in both master conventions, the two deformations, the positivity decomposition, the differential conservation law and the moving flux.
