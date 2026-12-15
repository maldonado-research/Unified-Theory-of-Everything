# Does the reconstructed metric satisfy all five-dimensional vacuum equations?

**Yes, in the static region, precisely when its scalar master residual vanishes.** This statement concerns the metric obtained by the specified reconstruction. It does not prove that every perturbation admits that representation. The [exact check](check_vacuum.py) differentiates the five-dimensional metric directly, treating the mass, radius and angular eigenvalue symbolically. No time Fourier transform, large-frequency approximation or small-mass expansion enters the test.

## Input to the test

Use [Kodama and Ishibashi](https://arxiv.org/pdf/hep-th/0305147v3), Eqs. (2.4), (2.13), (3.6)–(3.8), (3.11) and (3.13)–(3.14), with the conventions in [the literature comparison](SOURCES.md). Write $m=\ell(\ell+2)-3$, $x=\mu/r^2$, $q=m+6x$, $f=1+r^2-x$. Take $\ell\ge2$, $\mu\ge0$, $r>0$ and $f>0$. For static time $T$, let
$$
g=r^{3/2}q,\qquad \Omega=g\Phi,\qquad d=g'/g,\qquad V=fQ/(16r^2q^2)
$$
where primes denote radial derivatives and
$$
Q=(2160x^2-432mx-4m^2)r^2+1296x^3+(624m-144)x^2
     +36(m-12)mx+16m^3+60m^2 .
$$
Define the time-normalized residual
$$
\begin{aligned}
P&=g\left[\Phi_{TT}-f(f\Phi_r)_r+V\Phi\right]\\
 &=\Omega_{TT}-f^2\Omega_{rr}-(ff'-2f^2d)\Omega_r
 -\left[f^2(d^2-d')-ff'd-V\right]\Omega .
\end{aligned}
$$
Here $P$ denotes a wave residual, unrelated to material pressure or scalar momentum.

In longitudinal gauge the background is $\mathrm{diag}(-f,1/f,r^2\gamma)$ and the linear metric variation is
$$
h=Y\left(F_{TT}\,dT^2+2F_{Tr}\,dT\,dr+F_{rr}\,dr^2+2r^2F\,\gamma\right).
$$
The subscripts on $F$ denote components. For $\widehat D^2Y=-(m+3)Y$ and $W=(\Omega_{TT}+f^2\Omega_{rr})/(2rq)$ the reconstruction takes the form
$$
\begin{aligned}
F&=\frac{(2q-3rf')\Omega+6rf\Omega_r}{12r^3q},\\
F_{TT}&=W+fF,\qquad F_{rr}=W/f^2-F/f,\qquad
F_{Tr}=\frac{\Omega_{Tr}-f'\Omega_T/(2f)}{rq}.
\end{aligned}
$$
The term $W$ comes from the trace-free two-dimensional Hessian. The two connection terms proportional to $ff'\Omega_r$ cancel in its time-time entry.

## A residual that cannot hide in the angular trace

Write $E_{AB}=\delta(R_{AB}+4g_{AB})$ for the full spacetime. Before setting $P$ to zero the angular block is exactly
$$
\boxed{\displaystyle E_{ij}=Y\gamma_{ij}\,
\frac{m^2+3m+6mr^2+12mx+72\mu+54x}{6r q^2 f}\,P .}
$$
The multiplier is strictly positive since $m\ge5$. The angular equation projected onto a nonzero harmonic therefore enforces $P=0$. At a node of $Y$, one must project or compare harmonic coefficients. The trace-free angular part alone vanishes for arbitrary $\Omega$ and misses this test. Two additional identities with the same residual normalization are
$$
E_{Ti}=-\frac{P_T}{4r q f}\widehat D_iY,\qquad
E_{Tr}=\frac{3P_T}{4r^2 q f}Y.
$$
The remaining components are linear combinations of $P$ and its derivatives through order two. Consequently any sufficiently smooth solution of the master equation, for example a $C^4$ solution on an open region, supplies the vacuum equations throughout that region. Requiring $P=0$ at only one point would leave its derivatives uncontrolled.

## Reproducible algebra

1. The checker uses stereographic angular coordinates $u$ with $\gamma=(1+|u|^2/4)^{-2}I$. It leaves the value, gradient and Hessian of $Y$ arbitrary at $u=0$ apart from the eigenvalue trace. This suffices since the Ricci tensor uses two derivatives and the point can be chosen anywhere on the sphere.
2. Starting with **four independent** metric amplitudes, the code computes the background and perturbed Christoffel symbols, differentiates before evaluating at $u=0$ and checks all 15 symmetric components. It verifies that the first variation reduces to seven scalar coefficients multiplying the harmonic, its gradient, the angular metric times the harmonic and the harmonic Hessian.
3. The code substitutes the reconstructed fields and their derivatives. Each row is now a linear combination of derivatives $\partial_T^i\partial_r^j\Omega$ with $i+j\le4$ and coefficients in the rational function field $\mathbb Q(r,\mu,m)$. It eliminates derivatives with $i\ge2$ by subtracting multiples of $\partial_T^{i-2}\partial_r^j P$, starting with the highest time order. All seven remainders vanish identically. Recombination recovers every original row. The angular multiplier and two mixed coefficients above are checked separately.
4. A further rational example uses $\mu=47/5$, $r=23/5$ and $Y=4\cos^2\chi-1$ at $\cos\chi=3/5$, with $\ell=2$. Nine nonzero independent derivatives including the value of $\Phi$ are supplied at a point. The code fills the other derivatives directly from the equation for $\Phi$ and multiplies by $g/g(23/5)$ to keep the arithmetic rational. All 15 components pass. Reversing the potential sign, the time-radial metric sign or the angular metric sign gives a nonzero residual. Adding one to each of $\Omega_{TT},\Omega_{TTr},\Omega_{TTT},\Omega_{TTTT}$ in separate tests also fails.

The [wall calculation](JUNCTION.md) uses a different coordinate system. This bulk identity does not supply the boundary data, regularity at a horizon, a stability estimate or a nonlinear reconstruction.
