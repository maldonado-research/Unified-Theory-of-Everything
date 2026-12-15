# Which interior wave must pass through the donor?

The moving pressureless donor transmits a scalar wave at leading order. For one linear harmonic of degree $\ell\ge 2$, a required profile at the receiving end of the gap determines **one interior profile** on a specified null segment. The inverse is the identity plus a causal integral after matching the clocks. A jump in the second derivative survives passage through both vacuum regions and the dust. The dust alone, starting quiet, cannot supply the needed independent input.

## Domain of the inverse

Use the [donor conventions](../return_wave/DONOR.md), outward normals on both sides, and smooth background in the static regions. The donor is already dust. Let the receiver clock $t$ start at activation and the donor proper clock $\tau$ start where $U_o(0)=U_w(0)$. Subscripts $o,i,w$ mean donor exterior, donor interior and receiver respectively. Write dots for each trajectory's own proper derivative. Put
$$
 t(\tau)=U_w^{-1}(U_o(\tau)),\qquad
 \lambda=t'(\tau)=\dot U_o/\dot U_w>0,\qquad
 V_* = V_w(0).
$$
Take $0\le\tau\le S$ before $V_o(\tau)$ reaches $V_*$. The [timing bounds](DELAY.md) distinguish this condition from the arrival of a reply to an earlier signal at cutoff. The annulus has zero wave on the outgoing front $U_o(0)$, and the five dust states vanish at its first point. No disturbance from the receiver since activation has reached the dust in this window. For the continuation to earlier interior data also impose a quiet front at $U_i(0)$ for $V\le V_i(0)$ in the causal region. These are conditions on the perturbation.

The [receiver inverse](../causal/INVERSE.md) supplies $f_w(t)=\Phi_o(U_w(t),V_*)$. Define
$$
 F(\tau)=f_w(t(\tau)),\qquad
 f_i(\tau)=\Phi_i(U_i(\tau),V_i(0)).
$$
Use compatible traces with $F(0)=0$ and the desired regularity at the quiet front. Both are master fields. Neither is multiplied by a radius factor. Only the indicated segment of $f_i$ will be fixed, leaving the rest of the initial data undetermined.

## Two prescribed derivatives on the exterior

In coordinates $(s,V)=(\tau,V)$ along exterior rays $U=U_o(s)$ set $A_o(s,V)=\dot U_o(s)\mathcal V_o/4$, where $\mathcal V_j$ is the [master potential](../scalar/BULK_TEST.md) at the indicated point. The solution with the given top and front data obeys
$$
 \Phi_o(s,V)=F(s)+\int_0^s d\xi \int_V^{V_*} A_o(\xi,v)\Phi_o(\xi,v)\,dv .
$$
The rectangle stays outside the donor since $V_o$ increases. At the donor, hatted derivatives denote division of the inputs and outputs of [the dust equations](../return_wave/DONOR.md) by $\sqrt R$. Thus
$$
\begin{aligned}
 \widehat O_o(s)&= F'(s)+\int_{V_o(s)}^{V_*} A_o(s,v)\Phi_o(s,v)\,dv,\\
 \widehat I_o(s)&=-\dot V_o(s)\int_0^s A_o(\xi,V_o(s))\Phi_o(\xi,V_o(s))\,d\xi .
\end{aligned}
$$
Their sum differentiates the exterior trace along the dust. Local scattering generally makes $\widehat I_o$ nonzero even when the receiver has sent no wave.

## Solve the dust in transmission

The [five-state law](../return_wave/DONOR.md) uses $X=(y_o,y_i,a,b,j/\rho)^t$ with $2y_j=\sqrt R\,\Phi_j$ and $a=r_o-r_i$, $b=s_o-s_i$. The last two differences concern scaled derivatives. With the **unhatted** $I_o,O_o$ the two sides can be reconstructed in this order,
$$
\begin{aligned}
 r_o &= (I_o+O_o)/2+G_o H y_o,&
 s_o &= (I_o-O_o)/2+G_o\beta_o y_o,\\
 r_i &= r_o-a,& s_i&=s_o-b,\\
 I_i &= r_i-s_i-G_i(H-\beta_i)y_i,&
 O_i &= r_i+s_i-G_i(H+\beta_i)y_i .
\end{aligned}
$$
In particular $I_i=O_o-a+b+[G(H-\beta)y]$, with brackets meaning outside minus inside. Inserting these values and $p=(r_o+r_i)/2$ in equation (6) gives an ordinary linear initial value problem. For $j/\rho$ its last equation reads $-(\mathcal A_o+\mathcal A_i)/2$ for the time derivative. The algebra reconstructs the two original inputs and outputs, and $d(2y_j/\sqrt R)/d\tau=\widehat I_j+\widehat O_j$ preserves trace agreement. No division by the reflection coefficient or by $H$ is involved.

## Invert the last triangle

Use interior labels $(s,t)$ with $U=U_i(s)$ and $V=V_i(t)$, so here $t$ is a donor ray label. Put $A_i(s,t)=\dot U_i(s)\dot V_i(t)\mathcal V_i/4$. For $0\le t\le s\le S$,
$$
 \Phi_i(s,t)=\int_0^s\widehat I_i(u)\,du+\int_0^t\widehat O_i(u)\,du+
 \int_t^s d\xi\int_t^\xi A_i(\xi,\eta)\Phi_i(\xi,\eta)\,d\eta .
$$
Differentiation gives the wave equation and both prescribed characteristic derivatives on the diagonal. The answer is $f_i(s)=\Phi_i(s,0)$, with
$$
 f_i'(s)=\widehat I_i(s)+\int_0^s A_i(s,t)\Phi_i(s,t)\,dt .
$$
Both vacuum integral equations have unique solutions. Each iterated integral over $n$ nested rectangles is bounded in norm by $(C L^2)^n/(n!)^2$ for a potential bound $C$ in the displayed coordinates and maximum span $L$. The triangle has the additional ordering of its two coordinates. The dust ODE is uniquely solvable between these steps. Replaying the constructed fields satisfies the original transmission problem with the specified data.

## What the inverse preserves

There is a smooth kernel $K$ depending only on the background, the segment and the degree such that
$$
 \boxed{f_i(s)=F(s)+\int_0^s K(s,r)F(r)\,dr,}
$$
$$
 c(s)=K(s,s)=
 \int_{V_o(s)}^{V_*} A_o(s,V)\,dV
 +\frac54 d+h_o(\beta_o-H)
 +\int_0^s A_i(s,t)\,dt, \qquad d=2\rho .
$$
Here $h_o=12x/(k^2-3+6x)$, with $x=\mu/R^2$. To see this, let $\mathcal M F$ denote an integral against a smooth kernel from $0$ to $s$, allowed to differ in each occurrence. The exterior equations give $\widehat I_o=\mathcal M F$ and $\widehat O_o=F'+F\int A_o\,dV+\mathcal M F$. Write $P$ for the column multiplying $O_o$ in the inverse ODE for $X$. Variation of constants and one integration by parts give $X/\sqrt R=P F+\mathcal M F$. At fixed exterior inputs the rows acting on $X$ in $I_i,O_i$ multiply $P$ to give respectively
$$
 5d/4+h_o(\beta_o-H),\qquad 3d/4 .
$$
Thus the first interior integral $\int_0^s\widehat I_i$ equals $F(s)+\mathcal M F$ and the second $\int_0^t\widehat O_i$ contains only integrated data. In $f_i'$ the last vacuum integral therefore contributes $F(s)\int_0^s A_i(s,t)dt+\mathcal M F$. Altogether $f_i'=F'+cF+\mathcal M F$, giving the stated formula.

For the smoothness step, the iterated vacuum integrals with innermost point $(\xi,\eta)$ sum to a smooth multiplier of the source at that point. In the interior its outer integration rectangle is $[\xi,s]\times[t,\eta]$, because the nested intervals all contain $[\eta,\xi]$. In the exterior it is $[\xi,s]\times[V,\eta]$. At any fixed derivative order, differentiating the nested integrals removes at most that many integrations and adds at most polynomial factors in their number. The factorial bounds still give convergence. Reordering the remaining integrals in $f_i'$ over $0\le t\le\eta\le\xi\le s$ gives smooth triangular kernels.

### Sign and a closed expression for the diagonal

On each outward ray the integral of $A_j$ is $\dot U_j [P_M(r_{\rm hi})-P_M(r_{\rm lo})]/2$, using $dr/dV=f_j/2$ at fixed $U$. For $m=\ell(\ell+2)-3$ and vacuum mass $M$ on that side,
$$
 P_M(r)=-\frac r4-
 \frac{18M^2+r^4(4m^2+15m-96M)+r^2(11Mm-6M)}{4r^3(6M+mr^2)},\qquad
 P_M'=\mathcal V_j/f_j .
$$
In the [early dust window](../return_wave/RECEPTION.md) through exterior static time $0.003$, $4.68<R<4.7$ and $\dot U_o<0.26$ by the speed and mass bounds. The exterior radial span up to $V_*$ is at most $4.7-R$. In the exterior potential numerator put $x=M/r^2$ and $q=m+6x$. Keeping the negative terms only and using $q^2\ge24mx$, $q\ge6x$ and $q\ge m$ gives $\mathcal V_o/f_o\ge-11(1+r^{-2})/8>-1.5$. Inside, $\mathcal V_i/f_i=(m+15/4)/r^2-1/4>0$ up to $4.7$, where $f_j$ in these ratios denotes the static metric function. Thus
$$
 c(s)\ge \frac{5}{4}\frac{2(0.489)}{4.7^3}-0.26(1.5)(0.02)/2>0.007 .
$$
This controls the first correction only. For instance if $F(s)=B s^n+O(s^{n+1})$ with $n\ge 1$, then $f_i-F=c(0)B s^{n+1}/(n+1)+O(s^{n+2})$. A sign throughout a finite pulse does not follow.

### Saturation and derivative cost

At the [clamped join](../causal/JOINS.md), $f_w,f_w'$ are continuous and $J=[f_w'']>0$ for exact cancellation in the stated range. Brackets here mean right minus left. Since the integral gains one derivative,
$$
 [f_i'']=\lambda^2 J,\qquad
 [f_i''']=\lambda^3[f_w''']+3\lambda\lambda'J+c\lambda^2 J
$$
for ordinary one-sided derivatives and a clock map with continuous third derivative. For the [smoothed trigger](../causal/GATE.md), use the same mapped saturation layer $t(\tau_\epsilon(z))=t_\epsilon(z)$. With $\rho_{\rm gate}$ the smoothing density and $\nu$ the limiting trigger speed there,
$$
 \epsilon f_{i,\epsilon}'''(\tau_\epsilon(z))\longrightarrow
 \lambda_b^3 J\nu\rho_{\rm gate}(z)
$$
uniformly in the layer. The dust and vacuum kernels are fixed on a common compact window. The wall clock map and its first three derivatives remain bounded since $U_w'$ depends smoothly on $a,e,H$ with two bounded derivatives. The first two profile derivatives remain bounded, so all other terms vanish after scaling. Subscript $b$ denotes the limiting saturation event. Using $U_i$ itself as the ray parameter replaces $\lambda$ in the second-derivative jump and $\lambda_b$ in the scaled limit by their ratios to $\dot U_i$ at that event.

The cost measured by a **first** derivative behaves differently. For $F(0)=0$, $f_i'=F'+\int_0^s K_1(s,r)F'(r)\,dr$ with $K_1=c(s)+\int_r^s\partial_s K(s,z)\,dz$. Put $M_1=\sup |K_1|$. The inverse integral series has $L^2$ norm at most $e^{M_1 S}$ including its identity term, since each power is bounded by convolution with $M_1^n s^{n-1}/(n-1)!$ for $n\ge1$. Thus
$$
 \frac{\min\lambda}{\max\dot U_i}e^{-2M_1 S}\int_0^{t(S)}|f_w'|^2dt
 \ \le\ \int_{U_i(0)}^{U_i(S)}\left|\frac{df_i}{dU_i}\right|^2dU_i
 \ \le\ \frac{\max\lambda}{\min\dot U_i}(1+M_1 S)^2\int_0^{t(S)}|f_w'|^2dt .
$$
For a fixed degree and a common window containing saturation, the middle integral stays bounded and bounded away from zero as the trigger is smoothed toward the clamped law. The receiver profiles converge with their first derivatives by continuous dependence of the inverse on the gate and its first derivative. The limiting profile is nonzero. The constants here can be large. These estimates concern a master field in a chosen clock and normalization. A physical source preparing the data and a gravitational energy interpretation each require further arguments.

The [algebra checks](check_transmission.py) test the inverse junction, manufactured solutions in both vacuum integrals, the primitive and sign bounds, and derivative jumps under a changing clock.
