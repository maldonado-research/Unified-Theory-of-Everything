# A receiver that releases energy without a scheduled rotation

The [earlier construction](../coherent/MODEL.md) prescribes a rotation beginning exactly at the end of the pulse. Here the same local equations govern writing, release and the end of transfer. A small fraction of the energy in the store continually feeds a second radiation component. Its density, or its density relative to a conserved material marker, starts a force on the scalar. Field displacement then sets the strength and duration of the main transfer. Only the external source has a prescribed end.

## States and geometry

Use the [two-mode donor and initial gap](../wave_capture/NUMERICS.md), the [junction and clock equations](../coherent/MODEL.md) and the same decimal parameters. Take any initial donor position $(\cos\alpha,\sin\alpha)$, zero mode velocities and the fixed donor frequencies. The wall starts at $a=4.7$ with zero material energy above the tension. At first light $x=D=\rho=\phi=u=0$. With $H=\dot a/a$, scalar velocity $u=\dot\phi$ and bulk mass parameter $\mu$, set
$$
R=x^2/2+D+\rho,\quad e=V+u^2/2+R,\quad p=-V+u^2/2+R/3 .
$$
Here $x$ is a real amplitude, $D$ receives energy lost by the store, and $\rho$ receives the unmatched input and heat from scalar damping. Both baths are radiation. The [potential](../wave_capture/simulate.py) has its first crest at $\phi=0.0012$ with $V_b=0.01272$. Use the same cubic before the crest, the same shoulder of width $0.00003$, and the same quadratic tail of zero minimum. Write $[y]_0^1=\min(1,\max(0,y))$. Damping is $\gamma=1+7[(\phi-0.0012)/0.00003]_0^1$.

Let $j$ be the incident amplitude and let $j=0$ after illumination. There is no outward flux or later return. In wall proper time the equations are
$$
H^2=e(2+e)+\mu/a^4-a^{-2},\quad \dot\mu=-2a^4(1+e+H)j^2,
$$
$$
\dot H=a^{-2}-2\mu a^{-4}-(1+e)(3u^2+4R)-j^2.
$$
These quantities and times are dimensionless. The gravitational equations are postulated for the homogeneous wall.

## One material through all phases

Use $F=220$, $\delta=10^{-4}$, $\lambda=0.01$, and
$$
f=\frac{j}{[x^{32}+\delta^{32}+(j/F)^{32}]^{1/32}} .
$$
The response ignores incident sign in the state evolution because $fj$, $f^2$ and $(j-fx)^2$ are even in $j$. They can be evaluated directly from local power $j^2$. This loses the sign information. The store can have either sign after the transfer.
$$
\begin{aligned}
\dot x &=2fj-f^2x-(2H+\lambda)x-bu ,\\
\dot D &=\lambda x^2-4HD-L ,\\
\dot\rho &=(j-fx)^2+\gamma u^2-4H\rho+L ,\\
\dot u &=bx-V'-(3H+\gamma)u .
\end{aligned}
$$
The reference runs use $L=0$. The proof also admits $L=k[D-\zeta(D+\rho)]$, with rates and temperature assumptions in [THERMO.md](THERMO.md). The same $b$ in the two exchange terms gives zero net work from their sum. Storage loss, bath exchange and scalar damping are fully accounted for, giving
$$
\dot e=j^2-H(3u^2+4R).
$$
This is a work balance for the proposed states. A microscopic theory of the nonlinear response and its fluctuations is missing.

## Trigger and field profile

Define $s(y)=3y^2-2y^3$ on $[0,1]$, $W=0.00004$, $q=[\phi/W]_0^1$, $v=[(q-g)/(1-g)]_0^1$ and
$$
\chi=s\left(\left[\frac{D/M^2-z_0}{\ell}\right]_0^1\right),\qquad
b=M\left[\frac{0.161}{W(1-g)}30v^2(1-v)^2+P\chi(1-s(q))\right].
$$
The coefficient $P$ initiates transfer. The first term supplies most of the impulse. Its integral with respect to field position after dividing by $M$ is 0.161, chosen near the expected stored amplitude. Both terms vanish when $\phi\ge W$. Default values are $z_0=2.4\times10^{-6}$, $\ell=2\times10^{-7}$ and $P=50$.

| Name in the data | Scale $M$ | Reserved fraction $g$ | Physical question |
|---|---|---:|---|
| Standard | 1 | 0 | Is an energy-balanced density trigger sufficient in the ODE? |
| Volume | $n^{2/3}$ | 0 | Can reversible stress and force follow from one fluid energy? |
| Guarded | $n^{2/3}$ | 0.04 | Can a small displacement bypass the trigger? |

For the last two, a positive marker $n$ obeys $\dot n=-3Hn$ with $n=1$ at $a=4.7$. This gives $M=(4.7/a)^2$ without measuring a donor clock. The marker has no independent energy assigned to it and requires nonzero initial material information even when the energy above tension is zero. For the guarded profile, the construction of [THERMO.md](THERMO.md) uses the primitive of the shifted profile just as for $g=0$. Its density dependence is unchanged. The first 4% of the transfer interval is reserved for the starter. [The displacement test](SENSITIVITY.md) explains this choice.

The trigger and force profiles are continuously differentiable. The full right-hand side is locally Lipschitz in the states where $a>0$ and $n>0$, with one-sided evolution through the source cutoff. The [trigger proof](TRIGGER.md) follows the solution across the switches. It assumes immediate local response. It supplies no lower bound on the microscopic bandwidth needed.

## What the numerical events mean

[The solver](autonomous.py) uses the identity $\phi=u=0$ on the inactive branch up to threshold. The incident signal vanishes at cutoff but no material coefficient is reset. Event locations separate numerical integrations to resolve rapid changes, with the state passed continuously. [The independent solver](independent.py) uses rescaled variables and a separately implemented launch. The [spatial analysis](SPATIAL.md) treats a prescribed metric. Neither solver evolves bulk perturbations, a subsequent donor collision or external scattering.
