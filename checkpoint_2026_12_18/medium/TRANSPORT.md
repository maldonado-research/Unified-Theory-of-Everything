# An independent march and a test below subtraction precision

A second wave calculation confirms the change at the receiving wall when the shear modulus varies. Evolving the **differences themselves** resolves the small departure from a straight line in the shear parameter. It is possible to do this because the potential depends affinely on that parameter, even though the wave solution need not.

## One row of characteristic cells at a time

The [direct check](check_transport.py) uses the same background density, outgoing data samples, null labels and moving trajectories as the [integral solver](waves.py). It computes the radial map and propagation separately. In the core, start at the vacuum collar at $r=R_e$, $X=0$ with the known lapse and solve
$$
 r_X=N\sqrt F,\qquad N_X=N^2(r+m/r^3)/\sqrt F
$$
inward, where $m$ is the enclosed mass and $F=1+r^2-m/r^2$. In the gap solve $r_X=F$ with the exterior mass. The radii of the launch points and both worldlines must agree with the integral solver within $10^{-10}$. This checks the optical inversion for the prescribed mass profiles. It shares the input mass interpolation and the calculation of the trajectories.

Use $u=T-X$, $v=T+X$, $P=V/4$ with the [tensor potential](THIN.md), and $\Psi_{uv}=-P\Psi$. On a rectangular cell let $h,k$ denote its two null widths. Write $A_j,B_j$ for the old and new rows at column $j$, and $d_j=B_j-A_j$. Approximate the potential term by its midpoint value times the mean field at the two transverse corners,
$$
 d_{j+1}=d_j-\tfrac12 hk P_{\rm mid}(B_j+A_{j+1}).
$$
This is an explicit triangular system along the row. The code sums it with cumulative products and uses memory linear in the number of mesh intervals. At the initial data line $v=-u$, $\Psi_v=0$. Integrating $\Psi_u$ between two outgoing labels on the first common column gives their displacement difference minus the potential integral over the initial half-cell.

At each dust crossing define incoming differential increments $dI=\Psi_{u_i}\,du_i$ on the inner side and $dJ=\Psi_{v_o}\,dv_o$ on the outer side. The subscripts $i,o$ distinguish the two null charts. Write $D$ for the common dust value of $\Psi$. With normal toward larger radius and dust proper time $\tau$, the two normal derivatives multiplied by $d\tau$ are $dD-2dI$ and $2dJ-dD$. The [dust matching conditions](../../checkpoint_2026_12_14/tensor/JUNCTION.md) therefore give
$$
 dD=dI+dJ+\frac{3}{4R}(\beta_i-\beta_o)D\,d\tau,\qquad
 \beta_j d\tau=\sqrt{F_j\,d\tau^2+dR^2}.
$$
At the wall of radius $a$, $W=\Psi_{\rm wall}$, the Neumann condition on the unscaled tensor gives
$$
 dW=2\Psi_{u_o}\,du_o+\frac{3}{2a}\sqrt{F_o\,dt^2+da^2}\,W
$$
for increasing wall proper time $t$. Each incoming integral uses the known difference along a cell edge minus the source integral over the half-cell adjacent to the moving boundary. For an incoming $u$ derivative the subtraction follows by integrating $\Psi_{uv}$ along $v$ from the old $v$ to the boundary. Exchange the null directions for the other derivative. Use the mean of the two trace values in these terms and the geometric terms, and solve the resulting scalar linear equation for the new trace. The check follows the first arrival interval, before a reflected wave from the wall can reach the dust.

## Independent comparisons

For each row below use both $\chi=0$ and $1/2$, 240 steps for the source construction, and report the largest absolute discrepancies on the raw rescaled traces. AC is the clock profile of preparation A at the 1% mass allocation, with the launch aligned by rays and $\ell=20$. BS is the static support of preparation B at mass 9, fixed launch, $\ell=60$, a separate high-mass test. The final column divides the maximum discrepancy in the shear difference by the peak shear difference in the integral calculation.

| Case | Wall intervals | Dust | Wall | Relative shear discrepancy |
|---|---:|---:|---:|---:|
| AC | 100 | $1.76\times10^{-10}$ | $5.42\times10^{-10}$ | 0.228% |
| AC | 200 | $4.41\times10^{-11}$ | $1.36\times10^{-10}$ | 0.0570% |
| AC | 400 | $1.10\times10^{-11}$ | $3.39\times10^{-11}$ | 0.0142% |
| BS | 100 | $1.29\times10^{-9}$ | $3.95\times10^{-9}$ | 0.108% |
| BS | 200 | $3.21\times10^{-10}$ | $9.87\times10^{-10}$ | 0.0270% |
| BS | 400 | $8.03\times10^{-11}$ | $2.47\times10^{-10}$ | 0.00675% |

The absolute discrepancy in the integrated return from the exterior gap to the dust remains below $2\times10^{-14}$ on these grids. The wave discrepancies decrease about fourfold on doubling the resolution. Common errors can cancel in paired differences. Agreement between discretizations provides a convergence test and leaves common model assumptions untested.

## Exact equations for finite parameter differences

Take three equally spaced responses at $\chi=0,s,2s$. Write $P_j=P_0+jQ$ with $Q=sN^2\rho/2$ in the core and $Q=0$ in vacuum. Put
$$
 Y_0=\Psi_0,\quad Y_1=\Psi_s-\Psi_0,\quad
 Y_2=\Psi_{2s}-2\Psi_s+\Psi_0.
$$
Subtract the equations algebraically before computing,
$$
 (\partial_u\partial_v+P_j)Y_j=-jQY_{j-1},\qquad j=1,2.
$$
The two differences start from zero and obey the same homogeneous linear matching laws, since the trajectory and initial data are common. The same identity holds exactly for the linear cell recurrence when the source $-jQY_{j-1}$ uses the same transverse corners. The initial half-cell includes the $Y_0$ drive of $Y_1$. There is no extra drive at either worldline in the vacuum collar. No truncation in $s$ enters this identity.

Use $s=1/4$ and measure $b_\chi=(a(0)/a)^{3/2}\Psi_{\chi,\rm wall}/2$. For all four shapes choose mass $0.09395990584338171$, ray alignment, degree 20 and 800 wall intervals. In supremum norm define $S=\|b_{1/2}-b_0\|_\infty$ and $C=\|b_{1/2}-2b_{1/4}+b_0\|_\infty$. The code computes the corresponding combinations of $2Y_1+Y_2$ and $Y_2$.

| Shape | $S$ | $C$ | $C/S$ |
|---|---:|---:|---:|
| AS | $9.5812\times10^{-10}$ | $1.2042\times10^{-18}$ | $1.2568\times10^{-9}$ |
| AC | $1.3534\times10^{-10}$ | $5.8217\times10^{-20}$ | $4.3014\times10^{-10}$ |
| BS | $2.9006\times10^{-10}$ | $1.3163\times10^{-19}$ | $4.5379\times10^{-10}$ |
| BC | $1.7929\times10^{-11}$ | $1.3905\times10^{-21}$ | $7.7558\times10^{-11}$ |

The midpoint deviation from the chord is $C/2$. The second difference peaks at the final time sample in all four cases. Changes in $C/S$ from 400 to 800 intervals stay below 0.009%. A separate BC arithmetic control at 400 intervals uses an artificially enlarged step $s=10^5$ to bring the second difference above the rounding noise of three ordinary solves. Its discrepancy relative to the direct difference evolution is about 0.033%. That extreme value tests the algorithm only.

The tiny entries quantify a specific finite difference within a linear tensor model. They imply no comparable absolute accuracy for the original waveform, physical constitutive law or expansion signal. A three-point test alone cannot establish a uniform interpolation bound over general matter responses.
