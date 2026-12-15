# How quickly does the dust send a wave back?

**No immediate reflection.** The derivative of the incident master wave passes through the dust at leading order. The first reflected term is proportional to the time integral of the incident derivative. Its coefficient is positive and the same for scalar and tensor master waves. The *next* coefficient distinguishes them.

Use the [two-sided dust equations](DONOR.md), outward normals on both sides, donor proper time $\tau$, $d=2\rho=2m/R^3$ and $h=h_o=12x/(k^2-3+6x)$ with $x=\mu/R^2$, $k^2=\ell(\ell+2)$, $\ell\ge2$. The interior has $h_i=0$. Use null coordinates $U=T-r_*$ and $V=T+r_*$ on each side with $dr_*/dr=1/f$. Normalize the incoming and outgoing derivatives as
$$
 (I_o,O_o)=\sqrt R(\dot V_o\Phi_{o,V},\dot U_o\Phi_{o,U}),\qquad
 (I_i,O_i)=\sqrt R(\dot U_i\Phi_{i,U},\dot V_i\Phi_{i,V}).
$$
These are derivatives of the master wave at the donor. They do not directly measure energy or curvature at the receiving shell.

## The shell with two incoming signals

Write the five-state system as $\dot X=A X+B I$, $O=\mathsf S I+C X$, with $X=(y_o,y_i,a,b,j/\rho)$ as in the dust equations, and side order $(o,i)$. Eliminating the two normal derivatives gives
$$
O_o=I_i+a-b-[G(H-\beta)y],\qquad
O_i=I_o-a-b+[G(H+\beta)y].
$$
Here $\mathsf S$ exchanges the two sides. For initially unperturbed dust and wave traces,
$$
O(\tau)=\mathsf S I(\tau)+\int_{\tau_0}^\tau K(\tau,s) I(s)\,ds,
\qquad K(\tau,s)=C(\tau) E(\tau,s)B(s),
$$
where $\partial_\tau E=A E$, $E(s,s)=1$ as a matrix. The coincidence value is
$$
K(s,s)=
\begin{pmatrix}
3d/4 & -5d/4-h(\beta_o-H)\\
-5d/4-h(\beta_o+H)&3d/4
\end{pmatrix}.
$$
Indeed at zero state both $\dot y$ equal $I_+=(I_o+I_i)/2$. The other two derivatives needed are $\dot a=(2d+h\beta_o)I_-$ and $\dot b=Hh I_--d I_+$, where $I_-=(I_o-I_i)/2$. Insert these into the output equations. In particular an exterior input $I_o=c(\tau-s)^{n-1}+O((\tau-s)^n)$ beginning at $s$, with quiet interior, gives
$$
O_o=\frac{3d(s)}{4n}c(\tau-s)^n+O((\tau-s)^{n+1})
$$
for positive integer $n$. As shown below, interior scattering enters one power later.

## Subtracting the return in the vacuum without dust

Hold the incoming exterior derivative fixed at the same trajectory. In the dust case let the interior be initially quiet. Compare with simply extending the exterior mass parameter into the region below this trajectory, also with quiet data. This comparison removes a return that the continued vacuum potential would already produce. It is local in time. There is no incident wave from a deeper boundary.

For either continuation the [master equation](../scalar/BULK_TEST.md) is $\Phi_{UV}=-\mathcal V\Phi/4$, with $\mathcal V$ the appropriate potential. The kernel carrying the transmitted derivative into the returning derivative from this region vanishes at coincidence and has first observation-time derivative $-\mathcal V/(4f)$. To see this, apply a unit step in the transmitted derivative, starting at $s$. In the inner characteristic triangle of duration $\Delta=\tau-s$ the leading field at a point of advanced coordinate $V(v)$ is $(v-s)/\sqrt{R(s)}+O(\Delta^2)$. Integrate the wave equation over a characteristic rectangle to see this estimate. The field at the boundary is the integral of incident plus returned derivatives divided by $\sqrt R$. The returned derivative itself is an integral of the field over a segment of length $O(\Delta)$, so for small $\Delta$ these terms can be absorbed in a supremum bound giving field $O(\Delta)$ and return $O(\Delta^2)$. A further substitution at fixed $U(\tau)$ gives
$$
 -\sqrt{R(\tau)}\,\dot U(\tau)
 \int_s^\tau \frac{\mathcal V}{4}\Phi(U(\tau),V(v))\dot V(v)\,dv
 =-\frac{\mathcal V(s)}{4f(s)}\,\frac{\Delta^2}{2}+O(\Delta^3),
$$
since $\dot U\dot V=1/f$. Smooth kernels locally follow by iterating these triangular integrals with smooth coefficients away from the horizon and center. Each additional bounded memory integral adds at least one power of elapsed time. Thus the direct transmission coefficient one on both passes suffices for this contribution.

Denote the resulting exterior difference kernel by $K_*$, with diagonal $K_0=3d/4$. Its first observation-time derivative at fixed input time is
$$
\begin{aligned}
K_1&=\partial_1 K_*(s,s)
 =[(\dot C+CA)B]_{oo}+\tfrac14(\mathcal V_o/f_o-\mathcal V_i/f_i)\\
&=\boxed{\left(\frac{33}{8}-\frac32 h\right)\beta_o d
               -\frac{15}8 H d+\frac98 d^2}.
\end{aligned}
$$
For the reduction use $\dot d=-3Hd$, $\dot h=-Hh(2-h)$, $\dot\beta_o=H(d-\beta_o)$ and $\dot H=-d(\beta_o+d)-1-H^2$. In the potential contrast substitute $1/R^2=(\beta_o+d)^2-H^2-1$ and $\mu/R^4=(\beta_o+d)^2-\beta_o^2$. The [symbolic check](check_symbol.py) constructs the matrices by differentiating the state equations. Since $0<h<2$, $\beta_o>0$ and $H<0$, the slope is strictly positive. This controls a neighborhood of coincidence for each fixed degree. It gives no sign constraint on the entire delayed response.

## Tensor comparison and frequency dependence

Use the [tensor master variable](../../checkpoint_2026_12_14/tensor/JUNCTION.md) $\Phi_T=R^{3/2}h_T$ at the shell. The continuity of $h_T$ and its normal derivative gives $[\Phi_T]=0$ and $[n\Phi_T]=-3d\Phi_T/2$. Put $y=\sqrt R\Phi_T/2$. Both reflected corrections are $3dy/2$ and $\dot y=I_++(H/2+3d/4)y$. The tensor potential contrast divided by four is $9\mu/(16R^4)$. Thus $K_0$ agrees and
$$
K_1^{\rm tensor}=\frac98\beta_o d-\frac{15}8 H d+\frac98 d^2,\qquad
K_1-K_1^{\rm tensor}=\frac{3(k^2-3)}{k^2-3+6x}\,\beta_o d>0 .
$$
The excess increases with degree at fixed dust event. The comparison uses the stated master normalization in each sector.

For example, remove the common $\sqrt R$ from both input and output. This multiplies $K_*(\tau,s)$ by $\sqrt{R(s)/R(\tau)}$. For an input $e^{i\omega\tau}$ with a smooth envelope identically zero near the initial endpoint and constant near observation, repeated integration by parts gives the local scalar output difference divided by that input,
$$
 \frac{3d/4}{i\omega}+
 \frac{(33/8-3h/2)\beta_o d+9d^2/8}{(i\omega)^2}
 +O(|\omega|^{-3}).
$$
The second numerator is $K_1-H K_0/2-\dot K_0$. This asymptotic statement uses a smooth part of the local kernel at fixed degree and a nonzero envelope there. It does not describe a monochromatic steady state of the moving shells or account for feedback from the receiving wall.
