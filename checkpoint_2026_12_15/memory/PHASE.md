# A quiet history cannot change just one low oscillator at will

The [two phase preparations](NONLINEAR.md) can start with the same stress and opposite local volume changes. Which preparations could arise from a quiet reservoir? We give a necessary condition on the whole oscillator record using just the duration and integral of the drive. It requires no time derivatives of that drive.

## A low and high frequency test

Compare two material worldlines with the same [finite spectrum](../../checkpoint_2026_12_14/net/SPECTRA.md), including the allowed frequency and weight errors. On each, use conformal lag $s$ measured backward from the event. Suppose that on both histories the oscillators started quiet at most $D=5.5$ conformal units ago. Extend the drives $c g(\phi)u$ to zero before their respective starts, let $h$ be their difference and set $I=\int_0^D|h|\,ds$. For one group of weight fraction $\gamma$, write
$$
 N=16384,\quad p=\pi/T,\quad \omega_j=(2j+1)p,\quad
 |\widetilde\omega_j-\omega_j|\le10^{-8}.
$$
Use the first $N$ pairs of this group, indexed from zero. The [oscillator equations](../../checkpoint_2026_12_13/bath/ACTION.md) give the differences in the pairs at the event,
$$
 \Delta W_j=\Delta(Y_j+i\pi_j)=\lambda_j M_j,\qquad
 M_j=\int_0^D h(s)e^{i\widetilde\omega_j s}\,ds .
$$
Then
$$
 \boxed{0.00063\,|M_0|\ \le\
    \frac{0.31}{\sqrt\gamma}
        \left(\sum_{j=1}^{N-1}|\Delta W_j|^2\right)^{1/2}
          +5\times10^{-22} I .}                                    \tag{1}
$$
In particular, fixing all higher modes leaves at most $8\times10^{-19} I$ of change in the first complex moment of that group. This is a restriction on a coordinated change in many internal variables. Arbitrary freely prepared modes do not satisfy the zero-initial-data formula.

## The two test functions

Before frequency errors, put $L=2N-1$, $a=0.14$,
$$
 z_\pm=(D+T)/2\pm a,\qquad
 P_\pm(s)=\cos^L[p(s-z_\pm)] .
$$
The centers are in the gap between the maximum length of history and one return time. Every point of $[0,D]$ has distance at least $(T-D)/2-a\ge0.107$ from the nearest center modulo $T$. Thus $|P_\pm|\le0.9985^L$ on the whole history. These functions use only the tested odd frequencies. In a real cosine and sine basis with origin at $s=D$, the coefficient vectors are
$$
 b_j=B_j(\cos[\omega_j(z_\pm-D)],\ \sin[\omega_j(z_\pm-D)]),\qquad
 B_j=2^{1-L}\binom{L}{N-1-j}.
$$
Consequently $\sum B_j=1$, $\sum \omega_j^2 B_j=Lp^2$ by the value and second derivative at the center. The maximum is $0.0088<B_0<0.0089$. The two low-frequency vectors point at angles separated by $2pa$. For every real two-vector $v$ at least one satisfies $|b_0\cdot v|\ge B_0\sin(pa)|v|$. Indeed the sum of the two squared projections is at least $2B_0^2\sin^2(pa)|v|^2$ by resolving $v$ along the bisector and its perpendicular.

## Accounting for frequency errors

Use the [frequency replacement](../pulse/REACH.md) and [coefficient bounds](../pulse/ROBUST.md), moving the lowest pair first. To change $\omega$ to $\widetilde\omega$ apply
$$
 P_1(s)=P(s)+\frac{\omega^2-\widetilde\omega^2}{\widetilde\omega}
           \int_s^D\sin[\widetilde\omega(t-s)]P(t)\,dt .
$$
The multiplier outside the integral has magnitude below $b=2.001\times10^{-8}$. Each step multiplies the supremum bound on the history by at most $1+bD$. The resulting $\widetilde P_\pm$ have supremum below $5\times10^{-22}$ there.

For any other current frequency $\nu$, put $d_\nu=(\omega^2-\widetilde\omega^2)/(\widetilde\omega^2-\nu^2)$. Its coefficient vector is multiplied by $1+d_\nu$. The new vector at the moved frequency is
$$
 \operatorname{diag}(1,\omega/\widetilde\omega)b_\omega
  -\sum_{\nu\ne\omega}d_\nu\operatorname{diag}(1,\nu/\widetilde\omega)b_\nu .
$$
These follow by applying $\partial_s^2+\widetilde\omega^2$ and preserving the value and derivative at $D$. Since distinct frequencies remain separated by more than one, $|d_\nu|\max(1,\nu/\widetilde\omega)<b$ and $|\omega/\widetilde\omega-1|<b$. The sum of coefficient changes at one step is at most $2b$ times the previous sum of vector lengths. Over all steps the total change is below $0.000657$. The first step changes the lowest vector by at most $b$ and all later steps rescale it by factors within $b$ of one. Thus the total change of that vector is below $0.000004$. The larger of its two absolute projections still exceeds $0.00063|v|$ for nonzero $v$.

For the higher vectors before shifting, $\gamma/\lambda_j^2\le1.502(1+\omega_j^2/10000)$ implies
$$
 \gamma\sum_{j=1}^{N-1}|b_j|^2/\lambda_j^2
 \le1.502 B_0(1+Lp^2/10000)<0.161^2 .
$$
The changes in this weighted norm cost at most $0.000657/0.0047$ since $|\lambda_j|>0.0047\sqrt\gamma$. The final norm is below 0.31. In $\int_0^D h\widetilde P_\pm ds$ take $v$ to be the real and imaginary parts of $e^{-i\widetilde\omega_0 D}M_0$. Choose the better of the two low projections, bound the higher terms by Cauchy–Schwarz and use the history supremum bound to obtain (1).

## Application to the phase pair

In each group the [reference low moment](NONLINEAR.md) has imaginary part greater than $0.00096$. A rotation by $\pm0.01/m$ therefore changes it by more than $0.00096(0.00999/m)$. Compare either sign with the homogeneous history. Even allowing all higher modes to change, under $I\le1$ and $2\le m\le10^{11}$ the norm over **all groups** obeys
$$
 \left(\sum_{\rm groups}\sum_{j=1}^{N-1}|\Delta W_j|^2\right)^{1/2}
   >1.8\times10^{-8}/m .
$$
This follows group by group from (1), squaring and summing with $\sum\gamma=1$. Therefore neither exact phase-only preparation in this range can be produced with those quiet histories and this drive budget. This obstruction concerns the selected preparation. A different perturbed history can change many oscillator pairs together. It could even preserve their total energy, which is weaker than fixing the individual pairs. The inequality gives no lower bound on observable stress or on the fraction of initial data producing a local reversal.

The [checker](check_phase.py) verifies the coefficient identities, shift and projection estimates, norm conversion and final comparison.
