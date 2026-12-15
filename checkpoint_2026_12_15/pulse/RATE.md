# Necessary changes near an exact match

For a degree 20 reversal under [the exact history assumptions](REACH.md), take $I\le1$ and an exact match of **all** terminal pairs. Assume smooth solutions in the final 0.01 units of local conformal time, on the quadratic branch after transfer, with $|u|\le0.2$, $|\Theta|\le1$ on the pole trajectory, $\Theta=\nabla_a U^a/3$. Let
$$
 G=\nabla_a[(q^{ab}+U^aU^b)\nabla_b\phi],\qquad S=G-2\Theta u .
$$
Here $q$ is the induced metric, $G$ includes the divergence of the projected spatial gradient and a dot follows material proper time. Then
$$
 J=\sup_{0<x\le0.01}|S(x)|/x>120000 .
$$
At least one of $|\dot G|$ and $|\dot\Theta|$ must exceed 50,000 somewhere during this interval, in the units of the respective quantities. This conditional requirement does not establish that the actual evolution can reach those rates.

## A bound uniform in the number of modes

Use $c=n^{-1/3}$, $g=\sqrt8$, $Z=\sum\lambda_i Y_i$ and $f=cgu$. The [current and scalar equations](../../checkpoint_2026_12_13/bath/ACTION.md) give $\dot c=c\Theta$, $\dot u=G-3\Theta u-V'-g c^{-4}Z$. With backward lag $\partial_x=-c\mathcal D$,
$$
 \partial_x(1/c)=\Theta,\qquad
 \partial_x f=8c^{-2}Z+gc^2(V'-S).
$$
The two paths have $G(0)=\Theta(0)=0$. At the event $0.966<c(0)\le e^{1/2}<1.65$, hence $0.95<c<1.7$ throughout. The [homogeneous bounds](../scalar/MATERIAL.md) give $|\Theta_b|<0.017$, $|\dot\Theta_b|<1$, $|u_b|<0.035$ there. The common data give $|Z(0)|<0.00502$ and $|V'(0)|<0.008$.

Integrate the oscillator rotations backward from the common endpoint. The free terms cancel and
$$
 Z(x)-Z_b(x)=-\int_0^x K(x-y)h(y)\,dy .
$$
The [kernel](../../checkpoint_2026_12_14/net/SPECTRA.md) has $|K|\le101$ and $|h|\le3(1.7)(0.2)+0.162<1.2$, giving $|Z-Z_b|\le121.2x$.

To estimate the reference drift use forward conformal time $\eta$ from cutoff. The [turn bounds](../../checkpoint_2026_12_13/bath/TURN.md) give $|f_b|\le0.162$, $|Z_b|\le1.001(0.162)<0.163$ and shoulder exit by $\eta=0.046$. The absolute derivative of the reference drive is below 5000 throughout and below 2 after shoulder exit. Indeed,
$$
 \partial_\eta f_b=c_b^2[g_\phi u_b^2+
 g(b_{\rm tr}x_{\rm store}-V'-2Hu_b-g c_b^{-4}Z_b)].
$$
Here the coupling varies during the [earlier transfer](../../checkpoint_2026_12_12/autonomous/MODEL.md). Its derivative vanishes except on the shoulder where $|g_\phi|\le7/0.00006$ and $|u_b|<0.028$. Use $|V'|\le16$, $|x_{\rm store}|,|u_b|<0.18$, $c_b>0.966$ and $|b_{\rm tr}|<8500$. After exit $b_{\rm tr}=0$, $|V'|<0.008$ and $|u_b|<0.035$.

The reference drive vanishes at cutoff, so $\partial_\eta Z_b=K*\partial_\eta f_b$. Through lag 5.5 the integrated absolute difference from $100e^{-100\eta}$ is below 0.001. The turn occurs after $\eta=1.97$ and the early part has lag above 1.9. Therefore $|\partial_x Z_b|<2+5000(0.001+e^{-190})<8$ in the final interval. This gives $|Z(x)-Z(0)|<130x$.

## From drift to a rate

Subtract each trajectory's endpoint value from its equation for $\partial_x f$. Use $|\partial_x c^{-2}|\le2/0.95$, $|\partial_x c^2|\le2(1.7)^3$, $|\partial_x V'|\le0.0025(1.7)(0.2)$ and $|S_b|\le2(0.035)x$ since $G_b=0$ and $c_b\le1$. Bounding the two oscillator drifts with 130 and 8, respectively, gives
$$
 |\partial_x h(x)-\partial_x h(0)|\le(1230+8.67J)x .
$$
Integration gives $M\le1230+8.67J$ while the history test gives $M>8.5\times10^8(0.55/440)-90$. Thus $J>120000$. If both proper rates stayed at most 50,000, the common zeros and $c<1.7$ would give $J\le1.7(1+2(0.2))50000=119000$, a contradiction.

These bounds concern the past of one exact state. They do not exclude a different set of oscillator phases at a local volume maximum.
