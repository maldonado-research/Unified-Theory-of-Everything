# When does the receiver first feel the donor’s response?

The [marker perturbation](../pulse/MARKER.md) first launches the scalar master field at eighth order in elapsed time. With a [pressureless donor](DONOR.md) and quiet interior, the first returned change to the wall’s comoving spatial metric potential starts at **ninth order**. The corresponding comoving total density starts at **eleventh order**, with the opposite sign.

These are local right-hand expansions of the linear response per unit initial marker contrast, for one fixed scalar harmonic of degree $\ell\ge2$. The echo means the difference from the same calculation with the annulus extended as vacuum through the donor's location and no incoming perturbations. The direct wall response and ordinary vacuum scattering are present in both calculations. We assume regular solutions at the fronts, with no independent incident radiation or donor excitation. Powers of the elapsed time near the first ray give no estimate of the total returning energy or the size of the response at the bounce.

## The two rays

Use the [dust continuation and clocks](../../checkpoint_2026_12_14/tensor/PATHS.md). Write $x_*$ for the exterior tortoise coordinate, $U=T-x_*$ and $V=T+x_*$. Subscripts $w,d$ denote receiver and donor. Dots and primes on ray coordinates are derivatives with respect to wall proper time $t$ and donor proper time $s$ respectively. The wave launched at the homogeneous trigger $t_i$ hits the donor at $s_d$ and first returns at $t_r$ according to
$$
V_d(s_d)=V_w(t_i),\qquad U_w(t_r)=U_d(s_d).
$$
Both maps are strictly increasing outside the horizon. Denote static times by $T_i,T_d,T_r$. If $w=dx_{*,d}/dT$ is the donor's speed at contact, differentiation gives the frequency ratio
$$
\mathcal D = \frac{dt_i}{dt_r}
=\frac{V'_d}{U'_d}\frac{\dot U_{w,r}}{\dot V_{w,i}}
=\frac{1+w}{1-w}\frac{\dot U_{w,r}}{\dot V_{w,i}} .
$$
Here $\dot U_w=1/[a(1+e+H)]$, $\dot V_w=1/[a(1+e-H)]$. The two receiver factors refer to different events.

**Uniform timing bounds.** Across the launches of the [first-turn estimate](../../checkpoint_2026_12_13/bath/TURN.md) with the dust continuation,
$$
0.00112<t_r-t_i<0.00811,\qquad 0.71<\mathcal D<0.90 .
$$
To see this let $d_0=x_*(a(0))-x_*(R_e)$ at the last direct ray, with $R_e$ the emission radius. The donor's emission time is $-d_0$. From the launch bounds,
$$
d_-=\frac{4.699-4.6966}{1+4.7^2}<d_0<
d_+=\frac{4.7-4.6931}{1+4.68^2-9.402/4.68^2}<0.0004 .
$$
Through static time $0.003$ the donor has $4.68<R\le4.6966$ and $-0.16<w<-0.08$. On this radius range substitute $0.489057<m<0.489059$ and $9.391<\mu<9.402$ into
$$
w=-\frac{\sqrt{(\mu/(4m)+m/R^2)^2-1-R^2}}{\mu/(4m)-m/R^2}.
$$
The speed bound closes the radius estimate since $4.6931-0.16(1+4.7^2)(0.0034)>4.68$.

During the first $0.044$ wall units, $-0.017<dx_{*,w}/dT<0$ and $4.69<dt/dT=f(a)/[a(1+e)]<4.93$, where $f(r)=1+r^2-\mu/r^2$. Here $T_i$ denotes static activation time. The [marker calculation](../pulse/MARKER.md) uses that letter for a sensitivity instead. Up to activation the passive label grows at rate at least $0.01[(4.699/4.7)^4(0.16088)^2-2z_0]$ from the cutoff bound and passive solution, where $z_0=0.0000024$. Thus $t_i<0.0095$ and $T_i<0.0095/4.69$. At launch the tortoise gap exceeds $1.08d_-$ and is below $1.16d_++0.16T_i$. Its closure speed against the inward ray is $1+w$. Thus
$$
\frac{1.08d_-}{0.92}<T_d-T_i<
\frac{1.16d_++0.16T_i}{0.84}.
$$
On the return, the wall displacement gives $2(T_d-T_i)/(1.017)<T_r-T_i<2(T_d-T_i)$. These bounds keep $T_d<0.003$ and $t_r<0.044$, closing the assumed intervals. Conversion to proper time and bounding the two wall factors give the stated inequalities. No causal detour into the interior arrives earlier than the immediate radial return. The [interior light travel bound](../../checkpoint_2026_12_14/tensor/PATHS.md) also excludes a trip to the center and back before the first minimum. Scattering arbitrarily near the donor need not have a positive extra delay.

## From incident field to returned field

Write $k^2=\ell(\ell+2)$, $q=k^2-3+6\mu/a^2$, $g=a^{3/2}q$, $Y=g\Phi|_w$ as in the [master reconstruction](../scalar/MASTER.md). With $C$ from the marker calculation, define
$$
I=\frac{a_i q_i C}{56g_i}=\frac{C}{56\sqrt{a_i}}.
$$
The wall value of the unscaled master field starts as $I(t-t_i)^8$. On the first incoming front at the donor,
$$
V'_d\,\partial_V\Phi =
8I\left(\frac{V'_d}{\dot V_{w,i}}\right)^8(s-s_d)^7
+O((s-s_d)^8).
$$
Indeed $4\Phi_{UV}=-V_{\rm KI}\Phi$ with bounded potential along the two rays. Integrating along fixed $V$ changes the leading derivative by at most order eight. The opposite derivative of the incident field alone is of order nine at the donor, by integration through the width of the front at fixed $U$. Equivalently the coefficient of the lowest field power is constant along the unperturbed ray. These estimates follow by integrating the characteristic equation on the compact strip, with zero field before the front. The same argument transports a returned front at fixed $U$.

Allow a general leading **change** to the outgoing proper derivative at the donor,
$$
U'_d\,\partial_U\Phi_{\rm echo}
=B_n(s-s_d)^{n-1}+O((s-s_d)^n),\qquad n\ge8.
$$
Put $\tau=t-t_r$ and use only the echo increment for all perturbations below. At the receiver,
$$
Y=y_n\tau^n+O(\tau^{n+1}),\qquad
y_n=\frac{2g_r}{n}B_n\left(\frac{\dot U_{w,r}}{U'_d}\right)^n .
$$
The factor two comes from the receiver junction. In the shifted coordinates of the master reconstruction, $\dot Y=2g\dot U_w\partial_U\Phi-z+G(H+\beta)Y$ and $\dot z=\beta\dot Y-6aqJ$. All echo states start at zero. The bounded local equations give $Y,z,J=O(\tau^n)$ by integration. The potential acting on the reflected field at this edge cannot change the leading incoming derivative.

* An instantaneous reflection law with constant proper derivative ratio $\mathcal R$ at the front would give $y_8=2g_r\mathcal R I\mathcal D^8$.
* For [dust transmission](SYMBOL.md) this instantaneous ratio vanishes. Instead the first integral of the incident derivative enters with coefficient $\sigma=3m/(2R_d^3)$, where $R_d$ is the donor radius at contact. Thus $B_9=\sigma I(V'_d/\dot V_{w,i})^8$ and
$$
\boxed{y_9=\frac{2g_r}{9}\sigma I\mathcal D^8
                    \frac{\dot U_{w,r}}{U'_d}} .
$$
The extra factor outside $\mathcal D^8$ converts one interval of integration in donor proper time.

## A density equation without division by expansion rate

All variables here use the [shifted wall equations](../scalar/MASTER.md), dropping bars. Set $\beta=-(1+e)$, $h=e+p$, $K=k^2/a^2$, $L=1/(2aq)$, $G=3/2-12\mu/(a^2q)$. With $\delta T^t{}_i=J D_i Q$ for harmonic $Q$, define the comoving combinations
$$
\Psi_c=\Psi-HJ/h,\quad \Delta=\delta e-3HJ,\quad
p_c=\delta p+\dot p J/h,\quad W=\dot\Delta+3H\Delta .
$$
The following identity holds throughout any smooth vacuum-adjacent branch with $h>0$ and vanishing linear anisotropic stress,
$$
\boxed{\dot W=(\dot p/h-7H)W+3h(3h+\beta)\Delta
-\frac{q}{a^2}p_c-\frac{2h(k^2-3)}{a^2}\Psi_c .}
$$
In particular, this equation requires no ratio of $\dot p$ to $\dot e$. To derive it put $J_* = J+h L H Y$. Conservation and the density junction give
$$
W=qJ_*/a^2,\quad z=\beta Y-6a^3\Delta,\quad
\Psi_c=-LK Y/3+6a^3L\beta\Delta-HJ_*/h .
$$
Insert the shifted lapse $A$ into $\dot J=-3HJ-\delta p-hA$. The $\dot Y$ terms cancel against those from differentiating $hLHY$. Using $\dot H=(1-2\mu/a^2)/a^2+3\beta h$ and $\beta^2-H^2=f(a)/a^2$ gives
$$
\dot J_*=(\dot p/h-3H)J_*-p_c+
hL(G+1/2)K Y/3+6a^3 h L[3h+(1/2-G)\beta]\Delta .
$$
Eliminate $Y$ via $\Psi_c$ and use $(G+1/2)q=2(k^2-3)$ to obtain the identity.

## Two more powers before comoving density responds

At leading order $A=LH\dot Y+O(\tau^n)$ and $\dot\Psi=-L(K/3+H^2)\dot Y+O(\tau^n)$. In the [material equations](../scalar/MATERIAL.md), including the local transfer force if active, terms proportional to $\dot Y$ give
$$
\delta\phi=uLH Y,\quad \delta u=\dot u LH Y,\quad
\delta R=\dot R LH Y,\quad J=-hLH Y
\qquad\text{up to }O(\tau^{n+1}).
$$
For instance $3u\dot\Psi-uK B_4=-3uH^2 L\dot Y+O(\tau^n)$ since $B_4=-L\dot Y$. The force variation from internal states is $O(\tau^n)$ and integrates to higher order. The product of the background force and the perturbed lapse contributes to the leading clock shift. Thus $\delta p=\dot p LH Y+O(\tau^{n+1})$ and $p_c=O(\tau^{n+1})$. The leading change to comoving spatial curvature and density follows,
$$
\Psi_c=\psi_n\tau^n+O(\tau^{n+1}),\qquad \psi_n=-L_r K_r y_n/3,
$$
$$
\boxed{\Delta=-\frac{2h_r(k^2-3)\psi_n}{a_r^2(n+1)(n+2)}
           \tau^{n+2}+O(\tau^{n+3}) .}
$$
For dust this gives powers nine and eleven. The ratio of leading coefficients is independent of the input amplitude, Doppler conversion and explicit bulk mass. The background values $a_r,h_r$ still depend on the evolution.

## An instantaneous pressure ratio at the returning front

One can strengthen the pressure estimate. Use total comoving coordinates, where $J_c=0$. Momentum conservation gives $A_c=-p_c/h$ and energy conservation gives
$$
h(3\dot\Psi_c-KB_{4,c})=\dot\Delta+3H(\Delta+p_c).
$$
Write $\chi_c=\delta\phi_c$, $s_c=\delta u_c$ for the field perturbations in these coordinates. The velocity potential of the material is $u\chi_c/h_m$ with $h_m=4R/3>0$. Substitution into the scalar and number equations gives
$$
\dot s_c=\frac{u}{h}\dot\Delta+\cdots,\quad
\partial_t\delta\log n_c=\frac{1}{h}\dot\Delta+\cdots,\quad
\dot\chi_c=s_c-u p_c/h .
$$
The omitted terms are bounded linear combinations of the comoving matter variations and $\Delta$. In particular the internal equations in comoving proper time involve the lapse and local matter only. For fixed harmonic and fixed finite response system, subtract $u\Delta/h$ and $\Delta/h$ in the first two equations. The resulting system for the remainders, $\chi_c$ and the internal labels has zero echo data and forcing $O(\tau^{n+2})$. Integration bounds those states by $O(\tau^{n+3})$. Consequently
$$
p_c=\Delta/3+2u s_c/3-4V'\chi_c/3
=\left(\frac13+\frac{2u_r^2}{3h_r}\right)\Delta+O(\tau^{n+3}) .
$$
For the dust echo the two changes therefore begin together at order eleven. The ratio lies between $1/3$ and $1$ because $h=u^2+4R/3$. This ratio describes the leading echo increment only. It gives no single pressure law for arbitrary perturbations or later times.

## Central example

For the central launch with exponential response at rate 100 the trigger is at $t_i=0.00137004740$. The contact and return static times are $0.00055540868$ and $0.00081590757$. In receiver proper time $t_r=0.00388347429$, a delay of $0.00251342689$, with $\mathcal D=0.83060849$. For degree 20 the calculated coefficients are $y_9\simeq5.495\times10^{10}$, $\psi_9\simeq-8.834\times10^7$ and $\Delta_{11}/h_r\simeq3.178\times10^7$. These multiply very high powers of a short time interval in model units. They are not peak amplitudes.

The [checker](check_reception.py) tests the uniform timing inequalities with rational arithmetic, the wave and density reductions symbolically and the example with two trajectory resolutions and an independent finite-difference test of the clock derivative. It does not integrate the complete returning waveform.
