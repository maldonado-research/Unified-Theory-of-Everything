# What changes at first light?

The [preceding edition](../drive/MODEL.md) took the receiving material seriously from its first exposure. Its fixed law left too much energy in a bath for the closed shell to reverse. Here we **replace that material from first light**. The incident pulse supplies all initial energy above the tension. We postulate a coherent store with radiation pressure, a channel that writes into it and a subsequent, separately timed coupling to the scalar. No energy is injected by hand at cutoff. Programming those couplings is an idealization whose physical cost is unknown.

## Geometry and input

All times, radii, rates and densities are in the [inherited dimensionless model units](../wave_capture/NUMERICS.md). The shell has radius $a$, $H=\dot a/a$, energy density $e$ above tension and pressure $p$. A dot means wall proper time. Use the [donor equations, initial conditions, first-light delay and enclosure](../drive/GEOMETRY.md) with the decimal inputs in [simulate.py](../wave_capture/simulate.py). In particular $a_{\rm initial}=4.7$, $R_{\rm initial}=0.999(4.7)$ and $\mu_{\rm initial}=22.09$. The donor has unit initial position $(\cos\alpha,\sin\alpha)$ and zero mode velocities. Its two frequencies are $\omega,4\omega$. It drives the wall for $0\le s\le4\pi/\omega$ in donor time $s$. With velocity column $v$, input coefficients $G$, donor mass $m$, speed $R'$ and $B_s=\sqrt{1+R^2+(R')^2}+R'-2m/R^2$, take
$$
\sigma=\frac{ds}{dt}=\frac{B_s}{a(1+e+H)},\qquad
J=a^2j=-\sigma\sqrt{E_0a}\,G^Tv.
$$
The sign matters to the receiver. The gravitational source sees only power. We assume that no outgoing energy leaves the shell and that no later wave arrives. This differs from returning-radiation models.

The junction equations through both phases are
$$
H^2=e(2+e)+\mu/a^4-1/a^2,\qquad
\dot\mu=-2a^4(1+e+H)j^2,
$$
$$
\dot H=a^{-2}-2\mu a^{-4}-3(1+e)(e+p)-j^2,\qquad
\dot e=j^2-3H(e+p).
$$
Differentiating the constraint gives zero residual derivative. We evolve $H$, with no artificial choice of square-root sign at a turning point. The initial receiving wall at first light has $H<0$ and $e=0$. The scalar remains at $\phi=\dot\phi=0$ during writing.

## Write window

Let $x$ be the stored amplitude, $\rho$ the radiation density, $X=a^2x$ and $S=a^4\rho$. During writing take $e=|x|^2/2+\rho$ and $p=e/3$. Start $X,S$ at zero. Use
$$
\dot X=2fJ-f(f^TX),\qquad \dot S=(J-f^TX)^2,\qquad \|f\|\le F .
$$
The energy that misses the coherent store becomes trapped radiation immediately. The [control comparison](CONTROL.md) also treats internal rotations and passive loss. Both pieces redshift equally, so $a^4e=|X|^2/2+S=\int J^2dt$ and the [launch bounds](ANGLES.md) are independent of the controller. The coupling $F$ has units of inverse square root of model time, so its square is a rate. A larger permitted cap includes every smaller choice.

The accessible fraction at cutoff is $\eta=|X|^2/(2a^4 e)$. Radiation is never used as a second incident signal. The [uniform gravity tests](UNIFORM.md) require more than 94.452% accessible even for the most favorable stress, and more than 97.090% if the specified barrier is reached by the first turn. In particular **cap 34 or less excludes any first turn** throughout the [one-channel class](CONTROL.md), including vector stores. At cap 160 the optimized signed receiver clears both necessary tests. Actual dynamics still matter.

## Read window

At cutoff set $j=0$ and reset time to zero. The bulk mass is now constant. For a single coordinate take $x\ge0$ initially, define $u=\dot\phi$ and set
$$
\begin{aligned}
e&=V(\phi)+u^2/2+x^2/2+\rho, &
p&=-V(\phi)+u^2/2+(x^2/2+\rho)/3,\\
\dot x&=-\Omega(t)u-2Hx,&
\dot u&=\Omega(t)x-V'(\phi)-(3H+\gamma)u,\\
\dot\rho&=\gamma u^2-4H\rho,&
\Omega(t)&=\Omega_0\sin^2(\Omega_0(t-t_d))
\end{aligned}
$$
during $t_d\le t\le t_d+\pi/\Omega_0$, with $\Omega(t)=0$ otherwise. Default $t_d=0$, $\Omega_0=5000$. Its integral is $\pi/2$, a complete rotation only in the absence of the other terms. The two work terms cancel in $\dot e$, and the friction heats the bath. The work balance alone does not derive the pressure from a microscopic action.

Use the [inherited potential](../wave_capture/simulate.py). For $0\le\phi\le w=0.0012$ it is $V_b q^2(3-2q)$ with $q=\phi/w$, $V_b=0.01272$. On the shoulder $r=(\phi-w)/d\in[0,1]$, $d=0.00003$, use $V=M^2[\sqrt{2V_b/M^2}-dr^3(1-r/2)]^2/2$. Thereafter $V=M^2(\phi-\phi_*)^2/2$ with $M^2=0.0025$ and $\phi_*=w+d/2+\sqrt{2V_b/M^2}$. The slope is continuous at both joins.

**Two coordinates.** A measured direction $X/|X|$ can be coupled to the scalar, with no component initially perpendicular to it. Alternatively take two identical componentwise couplings and the radial potential $V(|\boldsymbol\phi|)$ with the same radial damping. Together with the initial $\boldsymbol\phi=\boldsymbol u=0$ the data lie on the line through $X$. The vector equations preserve that line by uniqueness since the radial potential has locally Lipschitz gradient including the origin. In the positive direction they reduce exactly to the single-coordinate equations. This second construction avoids an angle-dependent read operation at the price of a second scalar component. In both cases $x(0)=\sqrt{2\eta e_0}$ in the reduced equations. We compare to a separate fixed projection that leaves the perpendicular energy in radiation.

**Damping.** The [sufficient construction](TURN.md) increases $\gamma$ from 1 to 8 on the shoulder. Separate controls use $\gamma=1$, $\gamma=0$ and $\gamma=500\rho^{3/4}$. The last borrows the form of the [HDblast heating prescription](ARCHIVE.md), with a different initial state and no leakage. For finite cap the residual bath is strictly positive. Then $W=(a/a_0)\rho^{1/4}$ satisfies $\dot W=125(a/a_0)u^2$. Exactly zero initial radiation is singular for the original thermal law. A cold solution and branches that start heating after a delay are possible. We do not substitute that initial state into the positive-bath comparison.

All these equations are homogeneous effective laws. We have no derivation of the incident phase, synchronization, a causal spatial extension, calibration precision, switching energy or particle content. They do not by themselves describe a quantum-gravity completion or an observed cosmology.
