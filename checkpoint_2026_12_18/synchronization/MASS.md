# Does the source fit inside the mass budget?

**The improved launch is still expensive.** A finite-time test gives a necessary mass contribution even if we give up the oscillator model. In the most favorable of the three tested preparations the estimate is about $2.69\times10^5$ times the fractional marker amplitude, in core mass-parameter units. The exterior mass parameter in the example is only $9.396$. This is a warning about these preparations. It does not assign a physical mass to a gravitational wave or constrain every possible source.

## A test independent of readout gain

Use the [three switched vacuum fields](DESIGN.md) with $b=2.4\times10^{-5}$, degree 20, peak-one zonal normalization and $\kappa_5^2=1$. Use the vacuum continuation in the switch, keeping the same data and velocity as the [local prediction](PREDICTION.md). The signed stress has zero static-frame energy density. Add an arbitrary **spherical** supporting stress, with density $\rho(T,r)$ per unit amplitude. It may have radial flux, tension, anisotropic pressure and time dependence. Require the total stress to satisfy the dominant energy condition and assume a regular isolated core with a vacuum collar. For signed marker amplitude $\delta$ use total stress $|\delta|D_{\rm sph}+\delta S$, where $D_{\rm sph}$ is the spherical support. Reversing the marker keeps the support positive. The nonzero angular harmonic carries zero total first-order Killing energy.

In an orthonormal frame the total stress must have $|T_{ij}|\le T_{00}$ and $|T_{0i}|\le T_{00}$. For the first inequality add the two future-null pair tests with both spatial directions reversed, and then use the opposite relative sign. The second follows from a timelike-null test. The same bound holds for the mean of the three angular diagonal entries. At fixed time and radius a spherical component drops out when subtracting any of these quantities at two angles. Consequently twice $\rho$ must be at least their absolute difference. Use the pole and $\theta=\pi/14$ with harmonic values $1$ and $-1/[21\sin(\pi/14)]$.

Denote signed radial pressure, tangential mean pressure and radial flux by $aY,cY,jY$ respectively. In the [stress code](check_stress.py) these coefficients are $R,B-kT/3,nr$ in the returned component convention, with $k=440$. Define

$$
 D(T,r)=\frac{1+1/[21\sin(\pi/14)]}{2}
       \max(|a|,|c|,|j|).
$$

Then $\rho\ge D$. On **any** central radial subinterval $I$, using conservation of the total Killing energy,

$$
 \frac{M_c}{|\delta|}\ \ge\
 \max_T\frac{2}{3}\int_I r^3 D(T,r)\,dr
 \quad\text{at first order}.
$$

Here the mass refers to the spherical perturbation. We keep the nonnegative supporting density when taking the absolute amplitude. The lapse cancels the radial proper-volume factor. The conversion to the mass parameter uses the [spherical field equation](../../checkpoint_2026_12_15/incident/SOURCE.md). The same conversion holds on a time-dependent spherical slice to linear order. In areal radius write its spatial metric as $dr^2/F+r^2d\Omega_3^2$ with $F=1+r^2-M(T,r)/r^2$. The intrinsic scalar curvature is $6(1-F)/r^2-3\partial_r F/r=-12+3\partial_r M/r^3$. The background extrinsic curvature vanishes, so its quadratic terms drop out of the linearized Hamiltonian constraint. With regular center this gives $\partial_r M=2r^3|\delta|\rho/3$ in the stated units. For stationary support one may take the time maximum **inside** the radial integral. This test is necessary only. A stress meeting the numerical floor need not be conserved or realizable by matter.

## Additional cost of a specified readout

For the [oscillator design](ACTUATOR.md) impose the same padding $\rho\ge16 f E_s$ and unit differential gain on the unweighted action. At the pole, for any two times separated by $dT$, use the norm of the signed stress difference divided by $|dT|$ as a lower bound on $\sup_T\|\partial_T S\|$. Call the largest of the tested secants $J(r)$. The speed bound then gives

$$
 \frac{M_c}{|\delta|}\ \ge\ \frac{16}{3}\int_I r^3 J(r)^2\,dr
 \quad\text{at first order}.
$$

This is a finite-time estimate and requires no exchange of the fast-switch and narrow-tail limits. Each interval also checks the other angular blocks in the addition theorem. They give no larger sampled secant maximum than the pole here. For fixed stress in the unweighted convention the speed term scales as $g_c^{-2}$. Moving the perturbation weight into a canonical oscillator normalization changes the meaning of fixed gain. The first, energy-condition test has no such convention dependence.

## Numerical estimates

The selected interval $4.685194\lesssim r\lesssim4.687908$ is the initial band reduced by $1.05b$ in $x=\arctan r$ at either end. Every backward vacuum cone required by the calculation stays inside the known band. The unknown radial continuation outside the cones cannot change this part of the answer. The switch derivative is the normalized beta density with parameters $(9,9)$ in scaled time. For $n$ radial intervals use $25n$ initial-data intervals and $6n$ time steps at each radius. The [check](check_mass.py) integrates in $x$ by Simpson quadrature with Jacobian $f$.

| Design | Spherical support | Stationary support | Padded unit-gain oscillators |
| --- | ---: | ---: | ---: |
| Longitudinal | $6.97\times10^{11}$ | $7.37\times10^{11}$ | $6.29\times10^{37}$ |
| Changed, $c=0$ | $3.16\times10^7$ | $3.17\times10^7$ | $2.23\times10^{28}$ |
| Changed, $c=1$ | $2.69\times10^5$ | $2.70\times10^5$ | $1.46\times10^{25}$ |

The table gives estimates of three **lower bounds**, at $n=64$. Changing $n$ from 32 to 64 changes all entries by less than 0.4%, and from 16 to 64 by less than 4%. Numerical quadrature and evolution are not interval-certified. The symbol $c$ in the design names selects the time component of the vector field in the preparation, independent of the pressure notation above.

The [donor jump](../../checkpoint_2026_12_15/incident/SOURCE.md) requires $M_c<\mu$ for a positive dust mass at fixed emission data. Consistency of the perturbative calculation needs a much smaller contribution. Dividing $\mu=9.3959905843\ldots$ by the most favorable entries gives nominal comparison scales **$3.49\times10^{-5}$** for flexible spherical support and **$6.44\times10^{-25}$** in the padded unit-gain convention. These scales indicate where the linear mass estimate alone would exhaust the exterior budget. They are not sufficient amplitudes or nonlinear bounds. Additional costs, including matter outside the tested interval, can only tighten the leading budget under the stated assumptions.

The small expansion residual is a **relative** precision. It survives rescaling the linear signal, but rescaling also reduces the measurable absolute contrast. The calculation leaves open alternative stresses, feedback of spherical support on the propagation, and the energy carried by the radiation at second order.
