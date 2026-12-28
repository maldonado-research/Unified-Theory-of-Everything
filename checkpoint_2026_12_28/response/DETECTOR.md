# A local tidal measurement of the returning wave

The [previous return experiment](../../checkpoint_2026_12_27/quiet/ECHO.md) sampled a gravitational master field along a light ray. Can one observer follow the signal with a clock? In the five-dimensional model, **one ideal radial tidal instrument in the vacuum gap suffices** for the calibrated experiment. We first relate a local curvature component to the master field. Then we move the signal from the light ray to a stationary observer.

## Which reading?

As in the [field equations](../../checkpoint_2026_12_19/compression/EINSTEIN.md), compare a test cloud with its entirely soft control. Let $\Delta$ extract the difference in the coefficient linear in both mass and incident amplitude, in the stated units. All lower-order fields, clocks, frames and source prescriptions agree within the pair. Write $\phi$ for the corresponding scalar master field difference. Take a single known angular harmonic $Y_\ell$ on the unit three-sphere, $\ell\ge2$, with $k=\ell(\ell+2)$ and $m=k-3$. Set the anti-de Sitter radius to one and use $f=1+r^2$, $x=\arctan r$.

Take an orthonormal frame with timelike direction $\hat0$ and radial direction $\hat1$. In a vacuum region the tidal coefficient is

$$
 \boxed{\mathcal T=\Delta C_{\hat0\hat1\hat0\hat1}
       =-\frac{km}{3r^{7/2}}\,Y_\ell\,\phi .}
$$

Here $C$ with indices denotes the bulk Weyl tensor. With $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots$, the radial Riemann component is $1+C_{\hat0\hat1\hat0\hat1}$ in vacuum. The relative radial acceleration of momentarily comoving geodesics per unit infinitesimal radial separation has the opposite sign to this component. See [Podolský and Švarc](https://arxiv.org/abs/1201.4790), Eq. (11). An ideal observer could sample the tide with repeated local pairs of freely falling test masses. The acceleration of a supported station itself is a different quantity.

Background Weyl curvature vanishes. A change of observation point, tetrad or clock at mixed order therefore contributes zero when applied to it. Products of lower-order shifts and fields cancel between runs. This explains why a paired reading at equal proper times can use the background worldline and frame. The component is also invariant under radial boosts in that plane. A single instrument would see the superposition if other independent harmonics were present. We use a known excitation and choose a point with $Y_\ell=1$.

## Derivation from angular curvature

Use the longitudinal gauge amplitudes $A,B,C,H$ in the [vacuum reconstruction](../../checkpoint_2026_12_19/compression/EINSTEIN.md), suppressing the angular factor temporarily. The angular metric is $r^2(1+2HY_\ell)\gamma_{ij}$ for the unit round metric $\gamma$. In the orbit metric the perturbations of $g_{TT},g_{Tr},g_{rr}$ are $-2fA,B,2C/f$ times $Y_\ell$. Let $K_{ij}$ be the ambient sectional curvature of each orthonormal angular two-plane, $2\le i<j\le4$. Weyl tracelessness implies

$$
 \Delta\sum_{i<j}K_{ij}=-\Delta C_{\hat0\hat1\hat0\hat1}.
$$

Indeed the sums of the Weyl components $C_{0i0i}$ and $C_{1i1i}$ over angles are $-C_{0101}$ and $+C_{0101}$ respectively. Tracing once more over the angular directions gives the identity. These are frame indices.

By the Gauss equation, the angular sum equals half the intrinsic scalar curvature of the angular section minus three times the orbit squared norm of $D\log[r(1+HY_\ell)]$ to this order. Both second fundamental forms are pure trace because the angular metric varies conformally and the longitudinal shift has no angular components. The intrinsic variation is $(2k-6)H/r^2$ after halving and suppressing $Y_\ell$. The variation of the squared norm is $2fH'/r-2fC/r^2$, with prime at fixed $T$. Consequently the coefficient of the angular sum is

$$
 \frac{2mH}{r^2}-\frac{6fH'}r+\frac{6fC}{r^2}.
$$

Insert $\Omega=m r^{3/2}\phi$ and the vacuum constraints

$$
 U=\frac{\Omega'-r\Omega/f}{rm},\quad
 H=\frac{\Omega}{6r^3}+\frac{fU}{2r},\quad
 C=\frac{(rfU)'}{2r}-2H .
$$

The derivative terms cancel, leaving $k\Omega/(3r^5)$. Restoring the sign and harmonic gives the boxed result. The [algebra check](check_detector.py) also differentiates the orbit connection directly using $A=-C-H$, $B=\partial_T U$ and the vacuum equation for $\Omega$. It varies $R_{TrTr}/(-\det g_{\rm orbit})$ so the frame normalization is included. Terms with an angular index contracted between two orbit Christoffels start at second order in this linearized difference.

## From the null ray to the station

Take $a=0.8$, $d=0.00016857444798801247$, $u=T-x$, $v=T+x$, $z=(u-u_0)/d$, $y=(v-u_0-2a)/d$. The cloud lies at $a\le x\le a+d/2$. Its earliest return is at $y=0$. Set $x_o=a-d/2$ and $r_o=\tan x_o$. The station follows $z=1+y$ in the background. Measured from the first return, its proper time is $\tau=d\sqrt{1+r_o^2}\,y$. Thus the window lasts about $0.000241938$ time units. At $\ell=20$ the curvature multiplier is approximately $-57899.18$.

The rectangle $1\le z\le2$, $0\le y\le1$ lies in the gap, touching the inner edge at one corner. Take the vacuum limit there. The difference field on $y=0$ vanishes by causality. No independent incident difference or return from the emitter enters. Write $q(y)=\phi(1,y)$ for the earlier null trace, $F(y)=\phi(1+y,y)$ for the station trace after dividing by the curvature factor, and
$$
 P(z,y)=\frac{d^2}4\left[(k+3/4)\csc^2 x-\tfrac14\sec^2 x\right],
 \qquad x=a+d(y-z)/2 .
$$
Integrating $\partial_z\partial_y\phi=-P\phi$ along $y$ first and then along $z$ gives two equivalent reconstructions,

$$
 \phi(z,y)=q(y)-\int_1^z dt\int_0^y ds\,P(t,s)\phi(t,s),
$$

$$
 \phi(z,y)=F(y)+\int_z^{1+y} dt\int_0^y ds\,P(t,s)\phi(t,s).
$$

The second integral in $t$ is oriented. Both iteration operators have sup norm at most $\delta=\max |P|<6.1\times10^{-6}$ for degree 20, using the potential at $x=a-d$. Each trace determines the other with amplification at most $(1-\delta)^{-1}$ in these calibrated units. This bound concerns continuous histories. It gives no interpolation bound from a finite set of noisy samples.

The [previous ideal uniqueness proof](../../checkpoint_2026_12_27/quiet/ECHO.md) therefore applies to this local reading for the narrow cloud with known pressure laws. For the fixed [relaxation law](RELAXATION.md), the high-frequency slope is still one. Its additional causal integral acts one order later at the front. The nonzero tenth-order layer onset and the eleven differentiations for density recovery persist. Distinguishing unknown material laws is a separate [inference problem](DESIGN.md).

## Check against direct propagation

The [test](check_detector.py) reads the archived [null data](../../checkpoint_2026_12_27/quiet/echo.csv) and [new tidal data](tide.csv). It constructs cumulative integrals by solving polynomial moment equations on local stencils of 9 and 13 consecutive samples. Four iterations on the rectangle propagate the old data to the station, and separately the station data back to the ray. For the three instantaneous profiles, both directions agree with the [direct calculation](NUMERICS.md) within $10^{-10}$ of each null profile's own peak after removing the curvature factor. Skipping propagation gives errors of about $5.85$, $4.32$ and $3.02$ times $10^{-7}$ of the respective peaks.

The two calculations share the interior physics. This tests the observation path and normalization. The curvature observable is local in the five-dimensional vacuum. Its conversion to a four-dimensional instrument on the distant wall, the required sensitivity and the physical realization of a matched control remain open.
