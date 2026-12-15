# What can a uniform pulse excite?

A varying marker in the receiving material is sufficient to generate a pressure contrast, then a comoving density contrast. The calculation below follows their **first variations** from undisturbed geometry. Through release the reflected signal from the donor cannot yet arrive in this example. The later propagation to the turn uses a particular vacuum continuation. We do not know how much replacing it by a dynamical donor changes the numbers.

## Loading, transfer and gauge

The [marker calculation](MARKER.md) gives the data at cutoff. Use the central guarded row of [the launch table](../../checkpoint_2026_12_12/autonomous/AUTONOMOUS.json), the [material action](../../checkpoint_2026_12_13/bath/ACTION.md) with its rate-100 exponential comparison and the [scalar equations](../scalar/MATERIAL.md). All perturbations below are derivatives with respect to the initial fractional marker coefficient, multiplying a harmonic with maximum absolute value one. The radius, curvature, pressure and densities have the original dimensionless normalization.

In the shifted wall coordinates of [the gravity calculation](../scalar/MASTER.md), suppress bars. Use $c=n^{-1/3}$, $X=c^2x$, $d=c^4D$, $r_0=c^4\rho$, $B=b c^2$, $N=\delta\log n$, $\chi=\delta\phi$, $s=\delta u$, and $A$ for the lapse perturbation. Here $B=B(\phi,d)$ is the [guarded transfer profile](../../checkpoint_2026_12_12/autonomous/MODEL.md) with the factor $M$ removed. The internal response $Z$ and energy $E$ obey
$$
\dot Z=100(g u-Z/c),\qquad \dot E=gZu,\qquad g=\sqrt{\gamma(\phi)}.
$$
Thus $R=c^{-4}(X^2/2+d+r_0+E)$ and the scalar force is $F=c^{-4}(BX-gZ)$. Use $\dot X=-0.01X-Bu$, $\dot d=0.01X^2$ and $\dot r_0=0$. Initially the only nonzero matter variations are
$$
N=1,\quad\delta X=-2X/3,\quad \delta d=-4d/3,\quad\delta r_0=-4r_0/3.
$$
In particular the initial density perturbation is zero. Differentiation, with $d\tau=(1+A)dt$ to first order, gives
$$
\begin{aligned}
\delta B &=B_\phi\chi+B_d\delta d,\\
\delta F &=4FN/3+c^{-4}(B\delta X+X\delta B-g\delta Z-g_\phi\chi Z),\\
\dot{\delta X}&=-0.01(\delta X+AX)-B\dot\chi-u\delta B,\quad
\dot{\delta d}=0.01(2X\delta X+AX^2),\\
\dot{\delta Z}&=100[g\dot\chi+g_\phi\chi u-(\delta Z+Z(A+N/3))/c],\\
\dot{\delta E}&=(g_\phi\chi Z+g\delta Z)u+gZ\dot\chi .
\end{aligned}
$$
Use $\dot\chi=s+Au$. Evolve total $\delta e$ by conservation, set $\delta R=\delta e-us-V'\chi$ and check it against $4RN/3+c^{-4}(X\delta X+\delta d+\delta r_0+\delta E)$. Use the variable $V''$ of the cubic climb, shoulder and quadratic descent in the scalar equation. The crossing velocities are nonzero and the vector field continuous, so there is no jump in the tangent state. Split integration at all derivative changes.

## Gravitational boundary data

For this comparison continue the exterior vacuum potential across the would-be inner boundary. In the static coordinates put $U=T-x_*$, $V_c=T+x_*$ with $dx_*/dr=1/f$. Use the retarded coordinate $U$ and label the ingoing rays by wall time $t$ via $V_c=V_w(t)$. On $V_c=V_w(0)$ set the wave to zero. This fixes the incoming characteristic data and allows backscattering by the exterior potential. It replaces the later response of the inner shell. The background on the actual annulus retains its mass $\mu$.

Let $D=U_{\rm end}-U_w(t)>0$, $\xi=(U-U_w(t))/D$, $P=\partial_U\Phi$ and $\mathcal G=a^{3/2}q$. From the [master wave and junctions](../scalar/MASTER.md) we obtain
$$
\begin{aligned}
 \Phi &=Y/\mathcal G+D\int_0^\xi P(z,t)\,dz,\qquad
 x_*(r)=x_*(a)-D\xi/2,\\
 \left.\partial_tP\right|_\xi
 &=\frac{\dot U_w}{D}(1-\xi)\partial_\xi P-\frac{\dot V_w}{4}V_{\rm wave}(r)\Phi,\\
 \dot Y&=2\mathcal G\dot U_w P(0,t)-z_n+G(\beta+H)Y,\qquad
 \dot z_n=\beta\dot Y-6aqJ.
\end{aligned}
$$
Here $z_n$ is the inward normal derivative of the rescaled master field. $Y,z_n,P$ start at zero. The far end $\xi=1$ is a characteristic, requiring no new incoming signal. Check $z_n-\beta Y+6a^3(\delta e-3HJ)=0$ during evolution. The calculation assumes the linear model on a finite interval at each fixed degree.

**How long is the result independent of a possible return?** For the [spherical dust continuation](../../checkpoint_2026_12_14/tensor/paths.py), solve for the exterior time of activation $T_i$ via the wall proper clock. Find $T_d$ on the donor curve with $T_d+x_*(R(T_d))=T_i+x_*(a(T_i))$. Then find $T_r$ on the wall with $T_r-x_*(a(T_r))=T_d-x_*(R(T_d))$. Using the central launch gives the following wall proper times after cutoff.

| Event | Time |
|---|---:|
| Activation | 0.0013700474 |
| End of transfer at $\phi=W$ | 0.0031156573 |
| First possible return from activation | 0.0038834743 |
| Crest of the potential | 0.018579098 |
| Radius minimum | 3.19634332 |

The travel calculation assumes no independent incident signal or perturbed donor before activation. The return is a causal opportunity. Its amplitude and sign require the donor junction problem.

## Results

At the end of transfer compare comoving total density $\Delta=\delta e-3HJ$ and fractional material density at fixed scalar reading $(\delta R-\dot R\chi/u)/R$. The two columns refer to different physical quantities and different clocks.

| Degree | Comoving total density | Fractional material density at $\phi=W$ |
|---:|---:|---:|
| 2 | $6.15546\,10^{-9}$ | 21.5236 |
| 12 | $1.36553\,10^{-7}$ | 21.5085 |
| 20 | $3.58228\,10^{-7}$ | 21.4829 |
| 48 | $1.95556\,10^{-6}$ | 21.2982 |

For the later comparison use the local zero of $\Theta=\theta/3$. The coordinate event shift is $\delta t=-\delta\Theta/\dot H_b$. Add the integral of the lapse perturbation from cutoff to get the **proper** shift. Add $\dot R\delta t$ to $\delta R$ before dividing by $R$. Total density has zero time derivative at the unperturbed turn. Evaluate acceleration by [the intrinsic equation](../scalar/INTRINSIC.md), including the pressure shift and material acceleration. With $\kappa^2=\ell(\ell+2)/a^2$ and covariant velocity potential $v$ the latter term is $-\kappa^2[-\delta R/3+F\chi+(uF-\dot R/3)v]/(4R)$.

| Degree | Total density | Fractional material density | Proper shift | Change in $\mathcal D\Theta$ |
|---:|---:|---:|---:|---:|
| 2 | −0.000129841 | −0.435053 | +0.673249 | −0.0232751 |
| 12 | +0.000969330 | +0.849503 | −87.8324 | +1.71075 |
| 20 | −0.00196119 | −0.820243 | +220.732 | −8.82282 |
| 48 | −0.00200421 | −161.018 | −7801.77 | −50.8900 |

For example at a positive peak of a degree 20 marker pattern of amplitude $10^{-7}$ the first-order correction to $\mathcal D\Theta$ is about $-8.82\times10^{-7}$ against a positive reference $0.00380862$. The degree 12 correction has the opposite sign. Large coefficients, especially for the degree 48 clock, make extrapolation to a finite reversal unreliable. The response changes the field, pressure, velocities and gravity. Applying the [prepared-profile threshold](RELATED.md) to its material density alone would be invalid.

## Reproduction

Run `node transfer.mjs` in this directory. [Source](transfer.mjs) and [recorded output](transfer.json) use fourth-order Runge–Kutta, re-integrated steps at the joins, and Chebyshev interpolation and integration on the shrinking interval. The two runs use 14 and 24 intervals with initial retarded spans 0.90 and 0.94. The second halves every maximum time step. The output arrays list the junction, material and background maximum absolute residuals, then relative differences from reference values in column order (early density, release material, turn density, turn material, proper shift and acceleration).

The reference values came from a separate Python DOP853 calculation with up to 40 intervals, span 0.97 and relative tolerance $10^{-12}$, using the same equations. The finer JavaScript run agrees on all six outputs through relative difference $7\times10^{-8}$. The archived executable here is the JavaScript implementation. The initial zero data and the late boundary assumption are shared. Agreement tests numerical implementation and supplies no rigorous error enclosure or validation of those assumptions.
