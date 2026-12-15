# Same stress, opposite local volume changes

**Two analytic preparations can have identical stress everywhere on a round slice, identical number density and identical energy in every oscillator, yet give opposite local volume changes at a pole.** A change of internal phase is enough. Both total volumes retain strict minima in both preparations. A second construction makes the preparations arbitrarily close to the homogeneous turn in the values and first spatial derivatives of the matter fields.

These are local nonlinear solutions with freely specified data at a turn. We use the [analytic wall and vacuum extension](../scalar/BULK.md), which leaves bulk data free. We also derive a sufficient sign test for histories from quiet oscillators. The [history obstruction](PHASE.md) limits how the phase-only preparations could arise.

## An exact test allowing scalar gradients

Use the reflection-symmetric receiving shell, tension units and the [finite oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md) after the shoulder, with no further loading. Put $g=\sqrt8$, $u=\mathcal D\phi$ in material proper time, $c=n^{-1/3}$, $Q=X^2/2+d+r_0$,
$$
 E=\tfrac12\sum_i(Y_i^2+\pi_i^2),\quad Z=\sum_i\lambda_iY_i,\quad
 R=c^{-4}(Q+E)>0,\quad F=-g c^{-4}Z .
$$
Let the material velocity $U$ be normal to a round slice of radius $a_b$ with zero second fundamental form within the wall. Write $D$ for the spatial derivative using its physical metric $h$ and $w=|D\phi|^2$. The total stress excluding tension has
$$
 e=V+u^2/2+R+w/2,\quad p=-V+u^2/2+R/3-w/6,\quad
 q_i=-T_{Ui}=-uD_i\phi,\quad \Pi_{ij}=D_i\phi D_j\phi-h_{ij}w/3 .
$$
Here $p$ is one third the spatial trace. From the wall junction trace constraint,
$$
 \mathcal L={}^{(4)}\!R/6=e-e^2-3p-3ep+3q^2-\tfrac32\Pi_{ij}\Pi^{ij} .
$$
The momentum also constrains the bulk. The time-slice Codazzi equation gives $R^{(4)}_{Ui}=0$ initially. In the [projected gravity convention](../scalar/INTRINSIC.md) the wall Gauss equation thus requires $W_{Ui}=6(1+e)q_i-9\Pi_{ij}q^j$. Setting the Weyl flux to zero would in general spoil the construction.

The projected material Euler equation gives $\mathfrak a=(3F D\phi-D R)/(4R)$. The spatial flow gradient vanishes initially, and $\nabla_a\mathfrak a^a=D_i\mathfrak a^i+|\mathfrak a|^2$. The time-slice Gauss and Raychaudhuri equations yield the local test for $\Theta=\nabla_aU^a/3$,
$$
 \boxed{\mathcal D\Theta=\mathcal L-a_b^{-2}
        +(D_i\mathfrak a^i+|\mathfrak a|^2)/3 .}                         \tag{1}
$$
A positive sign gives a local volume minimum, a negative sign a maximum. At a common critical point of $R,\phi$ the last term is exactly $(3F D^2\phi-D^2 R)/(12R)$. Thus even if the entire stress and its spatial derivatives at that time are known, the oscillator force can affect the sign when $D^2\phi\ne0$.

## Reference bounds and a history condition

Subscript $b$ denotes the homogeneous first minimum for any of the [finite mixtures](../../checkpoint_2026_12_14/net/SPECTRA.md). The [turn proof](../../checkpoint_2026_12_13/bath/TURN.md), [clock bounds](../return_wave/GEOMETRY.md) and [material estimates](../scalar/MATERIAL.md) give
$$
 4.542<a_b<4.7,\quad 0.00226<\dot H_b<0.0068,\quad
 0<R_b<0.00051,\quad 2.85<t_b<4.05,\quad 0.966<c_b<1 .
$$
In particular $\mathcal L_b-a_b^{-2}=\dot H_b$. There is a useful **lower** bound on the magnitude of the drag. In conformal time $\eta=\int dt/c$ let $f=cg(\phi)u$ and let $Z_{\exp}$ be the rate-100 exponential filter on that same drive. The cited estimates give $|f|\le0.162$ and $|Z-Z_{\exp}|<0.000162$. For $1.97\le t\le t_b$, $P=c^3u>0.00065$ by the same lower comparison $\dot L\ge0.0066-10.1L$ from $t=0.41$ onward, $P\ge L>0$. Thus $f=\sqrt8 P/c^2>2.82(0.00065)$ throughout the last 0.5 conformal units. It follows that
$$
 Z_b>2.82(0.00065)(1-e^{-50})-0.162e^{-50}-0.000162,
 \qquad F_b<-0.0047 .
$$
The same force bound holds at any post-shoulder event with $c\le1$ if the spectrum satisfies the mixture estimates, the initially quiet history lasts between 0.5 and 5.5 conformal units, $|f|\le0.162$ throughout, and $f>2.82(0.00065)$ for the last 0.5. This uses the kernel integral error below 0.001 directly on the given drive, with no assumption of homogeneity. Combined with (1), it supplies a sufficient test at a common critical point with positive $D^2\phi$.

## Two preparations

Use the same $a_b,n_b,u_b$, labels and material velocity everywhere. Let $\chi$ be angular distance on the unit sphere from the chosen pole. For an integer $m\ge2$ take
$$
 \phi=\phi_b+\varepsilon(1-\cos m\chi),\qquad
 0<\varepsilon m^2\le0.024 .
$$
This is analytic since $\cos m\chi$ is a polynomial in $\cos\chi$. Allow spatially constant displaced pairs $Y_i,\pi_i$ with $Y_i^2+\pi_i^2=Y_{i,b}^2+\pi_{i,b}^2$. Hence $R=R_b$ and $F$ is spatially constant. The canonical positions are $q_i^{\rm osc}=(\lambda_i G(\phi)-Y_i)/\Omega_i$ with $G'=g$. The oscillator contribution $\sum_i\pi_i D q_i^{\rm osc}$ to the current potential equation is an exact gradient, compatible with initial rest.

For any two such phase choices all the initial stresses agree. The spatial curvature, time-slice second fundamental form, wall Israel tensor and required Weyl flux agree too. For local existence take the same analytic lapse in the [conformal metric construction](../scalar/BULK.md). The wall scalar curvature constraint determines the second time derivative of the metric factor. Neither the scalar gradient nor the internal phases change invertibility of the principal time block at rest. The material time coefficient is $4R/3>0$, the scalar equation is a wave equation, and the remaining pairs are transported. Conservation supplies the mixed wall constraint for analytic normal extension into reflected vacuum. This gives a local solution on each side, with no claim of matching a prescribed incoming bulk field or inner donor.

At the pole $w=0$, $D^2\phi=3\varepsilon m^2/a_b^2$, so
$$
 \boxed{(\mathcal D\Theta)_{\rm pole}
      =\dot H_b+\frac{3\varepsilon m^2 F}{4R_b a_b^2}.}                   \tag{2}
$$
For $\varepsilon m^2=0.024$ compare the reference pairs with their negatives. The reference force gives $\mathcal D\Theta<-0.0007$, while the sign-flipped force gives $\mathcal D\Theta>0.0097$. Any history satisfying the previous force condition and realizing those same local geometric and material data also gives the negative sign. The positive-force preparation violates that condition.

## Both total volumes still turn upward

With $\delta V=V(\phi)-V(\phi_b)$, expanding the exact stress gives
$$
 \mathcal L-\mathcal L_b=(4+e_b-3p_b)\delta V+2(\delta V)^2
       +(1+V+2u_b^2-R_b)w-w^2 .
$$
The field is more than 3.17 field units short of the potential minimum, so this whole range lies on the descending quadratic branch. Thus $|\delta V|\le0.008(0.012)$, $4+e_b-3p_b\le4+4(0.01272)$ and $w\le(0.024/(2a_b))^2<0.000007$. Consequently $\mathcal L-a_b^{-2}>0.00187$ everywhere.

Synchronize material clocks on the initial sphere as in [the volume comparison](../scalar/BULK.md). The slice volume and the sum of rest volumes have zero first derivatives. With common initial volume $V_0$ and proper-time derivatives,
$$
 \frac{V_{\rm slice}''}{V_0}=3\langle\mathcal L-a_b^{-2}\rangle>0.00561,\qquad
 \frac{V_{\rm rest}''}{V_0}=\frac{V_{\rm slice}''}{V_0}
                                  +\langle|\mathfrak a|^2\rangle .
$$
The divergence integrates to zero and the acceleration square in (1) cancels in the slice volume. These signs hold for every phase choice above.

## Arbitrarily close data with opposite signs

For each group select its lowest oscillator, using the set $J$ of these indices. Write $A=\sum_{i\in J}\lambda_iY_{i,b}$, $B=\sum_{i\in J}\lambda_i\pi_{i,b}$. The reference drive is nonnegative through the turn. In backward conformal lag $s$, its moment for each such oscillator obeys
$$
 \pi_{i,b}/\lambda_i=\int_0^{\eta_b} f(\eta_b-s)\sin(\Omega_i s)\,ds>0.00096 .
$$
Indeed $0.522<\Omega_i<0.525$, $\eta_b<4.05/0.966$, so the sine stays nonnegative. During the climb to $\phi=0.0012$ the lag is at least $2.85-0.044$. The sine there exceeds 0.80, and $\int f\,d\eta=\int g\,d\phi=0.0012$ on the climb. Since $0.66<\sum_{J}\lambda_i^2<0.67$, we have $B>0.00063$. Also $|A|<0.02$ from $\int f\,d\eta\le0.0012+2.83(0.00003+0.009)$ by the displacement bound.

Now choose
$$
 \varepsilon m^2=\frac{4R_b a_b^2\dot H_b}{3|F_b|}<0.022
$$
and multiply each $Y_{i,b}+i\pi_{i,b}$ for $i\in J$ by $e^{i\alpha}$ for $\alpha=\pm0.01/m$. Keep all higher pairs fixed. Then
$$
 Z(\alpha)-Z_b=A(\cos\alpha-1)-B\sin\alpha,\qquad
 (\mathcal D\Theta)_{\rm pole}=\dot H_b[1-Z(\alpha)/Z_b].
$$
The sine term dominates since $|\alpha|\le0.005$, $|\sin\alpha|>0.99|\alpha|$ and $1-\cos\alpha\le\alpha^2/2$. The positive rotation gives a minimum and the negative rotation a maximum.

At fixed finite spectrum the fields $(\phi,u,n,U,X,d,r_0,Y_i,\pi_i)$ on the slice approach their homogeneous values in spatial $C^1$ as $m\to\infty$. For the scalar gradient, the momentum flux and the required Weyl flux this argument gives only $C^0$ convergence. The second derivatives of the scalar need not approach zero. No common time interval of analytic existence or validity of the material law at arbitrarily short wavelengths is inferred. In fact the [phase constraint](PHASE.md) shows why changing only these low modes is difficult from a quiet launch. The [checker](check_nonlinear.py) verifies the stress and curvature contractions, pole identity, phase relations and numerical bounds.
