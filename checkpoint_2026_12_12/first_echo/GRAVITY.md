# Where the returning wave goes

A reflection inside the reservoir sends energy from the wall into the gravitational gap. An inward null stream gives a concrete exterior geometry if nothing is coming back from the bulk. In the two reference cases a deep enough source can even respond immediately to that stream without its reply reaching the wall before contraction. These statements require a quiet gap before the echo and the spherical transport assumptions below.

## One inward stream on each side

Use the [return calculation](RETURN.md) and its dimensionless tension normalization. Set $j=0$ and take two identical gaps. The wall emits $r_A=-h$ into the symmetric bulk channel. Assume conversion to radial null dust, with local power density $h^2/2$ on each side. The null dust carries the power only. A conversion law for a coherent phase would need additional physics.

Use advanced time $V$ and areal radius $\rho$ in each gap. The inward Vaidya metric and stress in these units are

$$
ds^2=-f\,dV^2+2\,dV\,d\rho+\rho^2d\Omega_3^2,\qquad
f=1+\rho^2-\mu(V)/\rho^2,\qquad T_{VV}=\mu_{,V}/(4\rho^3).
$$

This reverses the direction of the null stream in the [HDblast transport convention](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/bulk.md). The mass is constant in the empty interval between the early launch and the first echo. No overlap of oppositely moving dust streams is used here.

At $\rho=a(\tau)$ the positive exterior branch of the timelike normalization and the junction constraint give

$$
B_w=\frac{d\tau}{dV}=\sqrt{f+\dot a^2}-\dot a=a(1+e-H),\qquad
\frac{dV}{d\eta}=\frac{1}{1+e-H}.
$$

Indeed $f+\dot a^2=a^2(1+e)^2$. In the local rest frame $T_{VV}/B_w^2=h^2/2$, hence

$$
\dot\mu=\frac{\mu_{,V}}{B_w}=2a^4(1+e-H)h^2 .
$$

This is the mass parameter on **each** side. The split between the two copies has already been included. With $p=u^2/2-V(\phi)+r/3+P$ denoting the wall pressure, the balance and acceleration are

$$
\dot e+3H(e+p)=-h^2,\qquad
\dot H=a^{-2}-2\mu/a^4-3(1+e)(e+p)-h^2 .
$$

Here $V(\phi)$ denotes the potential. Differentiating $H^2=e(2+e)+\mu/a^4-a^{-2}$ gives the flux contribution $-2(1+e)h^2+2(1+e-H)h^2=-2Hh^2$ in $2H\dot H$. The acceleration equation is continued through $H=0$ as in the wall model. For an outward incident stream alone the retarded coordinate gives $\dot\mu=-2a^4(1+e+H)j^2$ and the acceleration term is $-j^2$. The simultaneous two-flux prescription in the return estimate goes beyond either one-stream construction.

## Why the two-flux signs also follow locally

Even with two directions present, one can derive the junction equations without assuming a global two-stream spacetime. Assume spherical symmetry, identical copies, the ordinary positive junction branch and Einstein gravity in the same units. On either side write the metric as $g_{ab}dx^a dx^b+\rho^2d\Omega_3^2$, with $a,b$ labeling the two orbit coordinates. Set $F=|\nabla\rho|^2$ and $\mu=\rho^2(1+\rho^2-F)$. For the dimensionless stress $\mathcal T$ the orbit components of the Einstein equations are

$$
6\mathcal T_{ab}=G_{ab}-6g_{ab}
=-\frac{3}{\rho}\nabla_a\nabla_b\rho+
\left[\frac{3}{\rho}\Box\rho-\frac{3(1-F)}{\rho^2}-6\right]g_{ab}.
$$

Subtract the orbit trace times $g_{ab}$ and contract with $(2\rho^3/3)\nabla^b\rho$. The product rule gives

$$
\nabla_a\mu=4\rho^3\big(\mathcal T_a{}^b-\delta_a^b\mathcal T_c{}^c\big)\nabla_b\rho .
$$

Let $T$ be the unit future wall tangent and $N$ the unit normal toward increasing radius. With $K_{ij}=g(\nabla_iN,e_j)$ in a tangent frame $e_j$, use the junction condition $K^i{}_j=3S^i{}_j-\delta^i_j\,{\rm tr}\,S$ for tension plus matter $S^i{}_j={\rm diag}(-1-e,p-1,p-1,p-1)$. Its angular and temporal parts give

$$
T\rho=aH,\qquad N\rho=a(1+e),\qquad
\nabla_T T=\kappa N,\qquad \kappa=1+e-3(e+p).
$$

Model the two local fluxes by pure radial streams on each side, $\mathcal T_{TN}=(h^2-j^2)/2$ and $\mathcal T_{NN}=(h^2+j^2)/2$. Inward flux has positive covariant $TN$ component for the chosen normal. The mass formula then yields

$$
\dot\mu=4a^3\big[\mathcal T_{TN}N\rho-\mathcal T_{NN}T\rho\big]
=2a^4\big[(1+e-H)h^2-(1+e+H)j^2\big].
$$

The orbit $TN$ and $NN$ equations give $\nabla^2\rho(T,N)=-2a\mathcal T_{TN}$ and $\nabla^2\rho(T,T)=-a(1+\mu/a^4+2\mathcal T_{NN})$, where $\nabla^2\rho$ denotes the Hessian. Differentiating $N\rho$ and $T\rho$ along the wall, using $\nabla_TN=\kappa T$, therefore gives

$$
\dot e+3H(e+p)=-2\mathcal T_{TN},\qquad
\dot H=a^{-2}-2\mu/a^4-3(1+e)(e+p)-2\mathcal T_{NN}.
$$

No division by $H$ is needed. These identities justify the local flux coefficients for the stated stress. They do not establish that arbitrary prescribed histories of $j,h$ are globally realizable by two streams or by the original sender. Additional radial pressure would change the acceleration and the mass law.

## What the first echo adds to the mass

Return to the one-stream case with no reply from the bulk ($j=0$) through the end of expansion. Write $A=a_5$, where $\eta=5$ is first return. Throughout the expansion interval under consideration $a\ge A$, $0\le\alpha=\arctan(aH)\le1.2$, $e\ge0$, $\mu\ge0$. The pre-echo bounds $R_0=r_0a_0^4>10^{128}$, $A^4r_5\ge R_0$ and $\alpha_5<1.16$ imply

$$
A^2=\cos^2\alpha_5\big[A^4e_5(2+e_5)+\mu_5\big]\ge 2R_0\cos^2\alpha_5,\qquad A>5\times10^{63}.
$$

Thus $0\le H<2.58/a$ and $0\le e\le\sec^2(1.2)/(2a^2)<3.81/a^2$ by the constraint. Set

$$
W_h(\eta)=\int_0^{\eta-5}R(s)^2\,ds,\qquad 5\le\eta\le7 .
$$

The echo has $h=\pm a^{-5/2}R(\eta-5)$, so $dW_h=a^4h^2d\tau$. This excludes the separate frictional heat. Before the end of expansion the exact mass and local energy relations are

$$
\begin{aligned}
\mu-\mu_5 &=2\int_5^\eta (1+e-H)\,dW_h,\\
2(1-2.58/A)W_h&\le\mu-\mu_5\le2(1+3.81/A^2)W_h,\\
\int_{\tau_5}^{\tau} a^3h^2\,d\tau'&=\int_5^\eta a^{-1}\,dW_h\le W_h/A .
\end{aligned}
$$

The last line measures energy lost per unit comoving solid angle in wall proper time. For $M=\int_0^2R^2\,ds\le1$ that loss is at most $2\times10^{-64}$, even though the relative correction in converting $2W_h$ to a mass increment is below $5.2\times10^{-64}$. These bounds describe the model's large radius. They do not provide that many digits of numerical accuracy.

For orientation, the [early-history check](check_independent.py) and [launch data](../wave_capture/RESULTS.json) give the following values at the nominal end of expansion, using $s=\eta_0+\alpha_0-5$ as the cutoff for $W_h$.

| Mixture | $\mu_5$ | $W_h$ | $\Delta\mu$ per side | Final $\mu$ at this cutoff |
| --- | ---: | ---: | ---: | ---: |
| Center | 9.395991 | 0.018593 | 0.037186 | 9.433177 |
| Offset | 9.396052 | 0.026072 | 0.052144 | 9.448196 |

The table uses numerical inputs and a nominal cutoff, without an interval enclosure. The integral bounds apply at the actual endpoint with its actual $W_h$. The full control integral $M$ includes later portions of the waveform that need not arrive during expansion. The mass at the wall tracks the incoming dust as well as any central object. It is not a measurement of the energy deposited in the donor's rest frame.

## Can the gap stay quiet long enough?

Assume $9\le\mu_5\le9.4$, as in both reference launches. The broad control $M\le1$ then gives $9\le\mu<11.5$ while there is no reply. In particular $f(a)/a^2=1+a^{-2}-\mu/a^4>0$. The wall remains far outside the marginal sphere

$$
\rho_{\rm tr}^2=\frac{\sqrt{1+4\mu}-1}{2},\qquad \rho_{\rm tr}<1.72 .
$$

An inward Vaidya region extending into a trapped interior is one possible sink. The marginal radius is nondecreasing for $\mu_{,V}\ge0$, whereas an outgoing radial null curve obeys $d\rho/dV=f/2\le0$ inside it. No future causal reply can escape that region as long as these assumptions hold. This identifies a local trapping condition. It neither locates a global event horizon nor shows that the original donor formed one.

There is also a finite travel-time test that requires no trapped interior. Suppose any inner response to the first echo originates at or below $c=7/4$. A fixed inner tube at this radius is timelike since $f(c)>0$ even at $\mu=11.5$. Require no earlier outbound data destined to reach the wall, no scattering in the exterior and no bulk emission apart from this response. Inward rays have constant $V$. The earliest possible reply starts at $V\ge V_5$ and its leading edge propagates through the unperturbed exterior. Radial outgoing null travel to even the initial radius $A$ requires

$$
\Delta V\ \ge\ 2\int_c^A\frac{d\rho}{1+\rho^2-9/\rho^2}>1.31 .
$$

A larger mass slows the leading ray. To verify the lower bound put $x=1/\rho$ and $b=4/(7\cdot1024)$. The integral from $c$ to infinity is bounded below by

$$
\sum_{i=0}^{1023}\frac{2b}{1+[(i+1)b]^2-9(ib)^4}>1.31039 .
$$

The omitted tail beyond $A$ is at most $2/A$. On the other hand, the [wall clock estimate](RETURN.md) applied up to the first possible reply gives onset of contraction within $1.17$ conformal units of the echo if no reply intervenes. This uses less than $1.17/(1-2.58/A)<1.18$ advanced units. The first reply therefore cannot intervene. This comparison concerns the exterior up to the signal front, even if the interior ceases to be one-stream after it reacts. No exact two-stream continuation behind the front is needed.

A silent absorbing tube is a boundary assumption. A material sender would need a trajectory, an absorption or re-emission rule, a momentum and energy balance, and matching to the interior. The travel-time bound does not apply to prior outgoing waves, scattering closer to the wall or a shallower source without a fresh calculation. During contraction the lower bound $a\ge A$ and the angle range are no longer assured, the local echo amplitude can grow and outgoing signals can meet a moving wall sooner. A shrinking wall could also approach the marginal sphere. Continuing past these regimes requires a new junction and transport analysis.
