# Independent check with a spatially uniform change in marker count

At the end of transfer, the finite reservoir and exponential approximation give almost equal background readings in the central launch. Their **derivatives** with respect to marker count differ by several percent. This can be checked without any spatial solver, source interpolation or differentiated kernel formula.

The [marker experiment](../pulse/MARKER.md) is changed here to a constant factor $m$ over the sphere. This changes the total count. Keep the central physical cutoff state $a,H,x,D,\rho,\mu$ fixed from [AUTONOMOUS.json](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json), with $\phi=u=0$ and all internal oscillators at rest. The passive phase permits this preparation. Evolve the spatially homogeneous geometry with the same junction law. A derivative $\delta$ below means $\partial_m|_{m=1}$ at the indicated event. These results provide a control for the homogeneous equations. They do not determine the angular response, returning waves or spatial stability.

## A numerical comparison

Use one group with $N=16384$, $T=6$ and the [specified weights](../../checkpoint_2026_12_13/bath/TURN.md). The comparison evolves its **own** orbit with $K_D(s)=100e^{-100s}$ in each element's conformal clock. Read $Z$ and the internal energy $E_b$ defined in the [material action](../../checkpoint_2026_12_13/bath/ACTION.md). Physical energy density in this sector is $E_b/c^4$.

| At the first $\phi=W=0.00004$ | Finite | Exponential | Finite divided by exponential, minus one |
|---|---:|---:|---:|
| $Z$ | 0.00392429302 | 0.00392413352 | +40.65 ppm |
| $E_b$ | $7.84379476\,10^{-8}$ | $7.84459578\,10^{-8}$ | −102.11 ppm |
| $\delta Z$ | $-1.161865\,10^{-5}$ | $-1.196757\,10^{-5}$ | −2.916% |
| $\delta E_b$ | $-1.435001\,10^{-10}$ | $-1.498769\,10^{-10}$ | −4.255% |

The percentages compare small derivatives. For example the absolute difference of the two energy derivatives is about $6.38\,10^{-12}$. A common delay cancels from the convolution at fixed field. [The onset calculation](CROSSOVER.md) identifies an analytic reason why early sensitivities can behave differently. The table comes from the full trajectory.

At the first upward crossing of $H=0$ the two homogeneous calculations agree to the precision rounded here.

| Quantity | Value | Marker derivative |
|---|---:|---:|
| Proper time since cutoff | 3.1963433 | 0.106902 |
| Radius | 4.6021556 | −0.00735733 |
| $\dot H$ | 0.003808624 | 0.000050703 |
| Total energy above tension $e$ | 0.01304931 | 0.0000084002 |
| $\log R$ | −7.893715 | −0.107362 |

## Calculation and checks

[uniform.py](uniform.py) uses $c=a/(4.7m^{1/3})$, $d\eta=dt/c$, $P=c^3u$, $X=c^2x$, $d=c^4D$, $r=c^4\rho$, $B=c^2b$ and $f=g\phi'$. After cutoff $r$ is constant. With the [guarded profile and potential](../../checkpoint_2026_12_12/autonomous/MODEL.md) the evolution in each launch's own $\eta$ is
$$
\begin{aligned}
 t'&=c,\quad c'=c^2H,\quad H'=c[a^{-2}-2\mu a^{-4}-(1+e)(3u^2+4R)],\\
 \phi'&=P/c^2,\quad P'=BX-gZ-c^4V_\phi,\quad
 X'=-0.01cX-B\phi',\quad d'=0.01cX^2,\quad E_b'=fZ,\\
 R&=c^{-4}(X^2/2+d+r+E_b),\qquad e=V+u^2/2+R .
\end{aligned}
$$
For $U_j=(Y_j+i p_j)/\lambda_j$ and $w_j=\lambda_j^2$, integrate $U_j'=i\Omega_j U_j+f$, $Z=\sum_j w_j\operatorname{Re} U_j$. For the exponential use one real variable with decay rate 100 and weight 100. The Runge–Kutta 3/8 rule acts on the rotating variables $e^{-i\Omega_j\eta}U_j$. Each earlier source in a stage thus rotates by the exact phase between abscissae. The abscissae are $0,1/3,2/3,1$ and the final weights are $(1,3,3,1)/8$.

For the derivative, the real-valued dynamical variables carry a complex step $m=1+i\,10^{-22}$ on each smooth branch. The oscillator values and their variations require distinct complex arrays because their phases already use $i$. The solver varies at fixed conformal time through the joins. Changes in join times contribute no jump to this tangent because the vector field is continuous. At an event $q=$ constant project any reading $B_*$ by
$$
 (\delta B_*)_{\rm event}=(\delta B_*)_\eta-B_*'\,(\delta q)_\eta/q'.
$$
Use $q=\phi$ or $H$ at the two readouts. The solver also follows two real launches with $m=1\pm10^{-4}$ through their own events and takes a central difference.

The conformal step limits successively are $2\,10^{-4},4\,10^{-6},2\,10^{-6},2\,10^{-7},2\,10^{-5},8\,10^{-6},1.2\,10^{-4}$. Steps end exactly up to root tolerance at activation, starter saturation, start and end of the main transfer, crest, shoulder end and turn. The real pair and exponential control use these steps. The finite tangent run repeats with all limits halved and quartered.

* Between the two finest runs the relative change of every nonzero tabulated finite value and derivative is below $10^{-6}$. The pointwise derivative of $Z$ at the turn converges more slowly, changing by about $1.6\,10^{-5}$ in relative terms.
* On the coarse grid the paired exit derivatives of $Z,E_b$ agree with the complex-step values to within $2\,10^{-5}$ relatively. The centered difference checks event timing and normalization.
* At all seven joins the code compares $E_b$ to $\sum_j w_j |U_j|^2/2$ and checks $H^2+a^{-2}-\mu a^{-4}-e(2+e)$. On the finest finite run the largest absolute residual including first variations is below $2\,10^{-12}$. These are numerical checks, without a rigorous discretization error bound.

Run with the repository's pinned Python environment and one BLAS thread. The output rows are transfer exit and turn. Their columns are $t,\phi,\dot H,e,p,\log R,a,E_b,u,Z,\eta$ with $p=R/3+u^2/2-V$. The four residual maxima are the junction and work checks, followed by their fixed-clock variations. Work residuals are omitted for the exponential control and shown as zero there.
