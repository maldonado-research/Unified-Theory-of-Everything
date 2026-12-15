# Resolving an interval of opposite motion

This calculation tests the [one-pattern example](MARKER.md) with $\delta=10^{-4}$, $\epsilon=.01$, $\mu=-C_p/2$, and the unshifted 16,384-mode spectrum with $T=6$. It solves the nonlinear intrinsic equations with a fixed conformal class. A [second calculation](SECOND.md) uses conserved variables, direct oscillators, different spatial nodes and a different time integrator.

## Scale and comparison

The initial radius is about $4.425999$, with $H_0=-2.4215050\,10^{-13}$ everywhere. The marker count density varies from about 0.99249 at the poles to 1.00250 at the equator. The physical stress is uniform. For reproducibility, use the formulas for the initial data. Rounding the radius or starting expansion to the digits printed here can overwhelm the signal.

Let $S_G=\partial_t\log V_G/3$, where $V_G$ is total volume on a Gaussian time slice. Use $P=\Theta_{\rm pole}$ for local material expansion divided by three. Polar symmetry keeps the material at the pole, so its proper time equals Gaussian time. The other elements need not stay on the Gaussian normals. The analytic comparison of two [synchronized material volumes](CLOCKS.md) is separate.

| At $t=\delta$ | Uniform marker | Varying marker |
|---|---:|---:|
| $S_G$ | $+6.26147\,10^{-17}$ | $+6.26151\,10^{-17}$ |
| $P$ | $+6.26147\,10^{-17}$ | $-6.22359\,10^{-17}$ |

In the second column of results, $V_G$ reaches a minimum near $t/\delta=0.985118616$ and a maximum near $1.017430601$. The polar patch continues to shrink. Between those two times the estimated logarithmic volume changes are $+4.07\,10^{-22}$ for the whole Gaussian slice and $-8.08\,10^{-22}$ for the polar rest element. We integrate the rates because subtracting two nearly equal volumes would lose the signal. These are very small dimensionless changes in a deliberately tuned example.

## Independent time coefficients

Use $x=\cos\chi$, $y=1-x^2$, $h=a^{-2}e^{-2b}$, $f=yh$, $w=U_x$, $G=U^t=\sqrt{1+fw^2}$ and $U^x=fw$. The symbol $G$ here denotes the Lorentz factor. Set $N=n^{1/3}$ and $\mathcal D=G\partial_t+U^x\partial_x$. The following equations specify [series.py](series.py). See [LOCAL.md](LOCAL.md) for the gravitational conditions and domain of applicability.
$$
\begin{aligned}
 b_t&=H,\quad h_t=-2Hh,\quad J_t=3HJ,\quad J=e^{3b},\\
 H_t&=\mathcal L-2H^2-h\left[1-\tfrac23\Delta_0 b-\tfrac13 y b_x^2\right],\\
 \phi_{tt}&=-3H\phi_t+h(\Delta_0\phi+y b_x\phi_x)+F-V_\phi,\qquad
 \Delta_0 A=y A_{xx}-3x A_x .
\end{aligned}
$$
In the material frame set $z=(\mathcal D\phi)^2$ and $r=z-\phi_t^2+f\phi_x^2$. Use $e=V+(z+r)/2+R$, $p=-V+z/2-r/6+R/3$, $\mathcal L=e-e^2-3(1+e)p+3zr-r^2$. Put
$$
 A_0=3HG+h[y(w_x+b_x w)-3xw]-Hfw^2/G .
$$
Eliminating $\mathcal D R$ from the spatial Euler equation and differentiating the Lorentz factor gives
$$
\begin{aligned}
 (G-fw^2/(3G))w_t={}&-fw w_x+(fb_x+hx)w^2\\
 &+\frac{F(3\phi_x+4w\mathcal D\phi)-R_x}{4R}+\frac{wA_0}{3},\\
 G_t={}&fw(w_t-Hw)/G,\quad
 3\Theta=A_0+fw w_t/G,\\
 \mathcal D R={}&-4R\Theta-F\mathcal D\phi,\qquad
 \mathcal D N=-N\Theta .
\end{aligned}
$$

For each nonnegative integer $j$ introduce the real moment
$$
 L_j=\operatorname{Re}\sum_i\lambda_i(i\delta\omega_i)^j(Y_i+i\pi_i),\qquad
 m_j=\operatorname{Re}\sum_i\lambda_i^2(i\delta\omega_i)^j .
$$
Hamilton's equations imply
$$
 \mathcal D L_j=N L_{j+1}/\delta+g m_j\mathcal D\phi,\quad
 F=-gN^4 L_0,\quad \mathcal D E=gL_0\mathcal D\phi .
$$
The initial $L_j$ vanish. Thus each time coefficient uses only a finite number of moments. Computing $L_0$ through degree $k$ needs at most $m_0,\ldots,m_{k-1}$, each summed over **all** frequencies. Closing the array by zero at $j=k+1$ has no effect on these coefficients. This device would require modified initial moments for a prepared nonquiet reservoir.

Use ordinary power series in $t/\delta$ with products by convolution. The right side at order $j$ determines order $j+1$ in the state. Subtract the two near-critical terms in $H_t(0)$ algebraically before floating-point evaluation. Differentiate in $x$ on Chebyshev–Lobatto nodes after removing a spatial constant. The spherical average uses weights $2\sin^2(\pi j/m)/m$ at $x_j=\cos(\pi j/m)$, $0\le j\le m$. In particular $S_G=\langle JH\rangle/\langle J\rangle$.

## Checks and limits

Run `python -B check_series.py` and `python -B check_second.py`. The first compares time degree and angular order $(14,20),(20,32),(28,48)$, sums the conserved number, checks the Lorentz factor, and checks the polar energy identity $R/N^4-E=R_0/N_0^4$. It bounds the peak of the **truncated** polar polynomial using its slope and curvature, and checks approach to the scaled limiting rates $\pm6.24370\,10^{-5}$ as $\delta$ decreases. The independent integrator follows the individual oscillators. Its finest two rates agree with the series to better than $10^{-8}$ relatively in the recorded run.

The numerical test concerns a short branch of an analytic model. Convergence tests do not bound the continuum remainder or show that a corresponding solution extends to the original donor. The two-to-nine parts per million result from [the previous linear experiment](../memory/SOLVER.md) describes different initial conditions and a different comparison.
