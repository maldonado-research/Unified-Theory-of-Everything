# Can a wave bath reproduce the original friction law?

The [earlier equations](../wave_capture/WALL.md) remove energy from a scalar at rate $\gamma u^2$ per unit physical volume and add it to radiation. They assign no separate pressure to the transfer itself. We ask whether a collection of conservative wave channels can do exactly this on a moving shell.

**In the class below, exact heating with constant nonzero $\gamma$ requires a pressure response.** A bound on its derivative is sharp. It concerns a local constitutive law, which specifies the response for different endpoint states and rates. Matching one prepared history requires less.

## Setup and signs

Per unit comoving solid angle, take a finite number of independent internal half-lines with the [radiation action](CURRENT.md). Each has a continuum of modes. Denote their endpoint values by $w_i$ and their proper-time velocities by $v_i$. Hold these unscaled variables fixed when varying $q=a^3$, the volume factor. There are no incident waves on the heat lines. Each outward wave obeys $w_{i,\xi}/a=-v_i$ at the endpoint. Thus their boundary variation is $-v\cdot\delta w$ and their total injected power per comoving volume is $|v|^2$. Radiation already on the lines has pressure $r_h/3$ and obeys $\dot r_h+4Hr_h=|v|^2/q$.

The additional endpoint action is a smooth one-form $\int \alpha_a(X)\dot X^a\,d\tau$ on $X=(w,q,\phi)$. No potential, additional variables, explicit time dependence or other rate dependence is included in this coupling. Its lapse energy vanishes. Variation gives $\Omega_{ab}\dot X^b$ with $\Omega_{ab}=\partial_a\alpha_b-\partial_b\alpha_a$. Write

$$
S=\Omega_{ww},\quad X_\phi=\Omega_{w\phi},\quad c=\Omega_{wq},\quad p=\Omega_{q\phi},\quad u=\dot\phi .
$$

With $P_h$ the pressure of the endpoint interaction alone, and $F_h$ its force on the scalar per unit physical volume, the equations are

$$
(I-S)v=X_\phi u+c\dot q,\qquad
P_h=p u-c^Tv,\qquad qF_h=-X_\phi^Tv-p\dot q .
$$

Antisymmetry gives $qF_h u+P_h\dot q+|v|^2=0$. The symmetric part of $I-S$ is the identity, so its inverse always exists and has Euclidean norm at most one.

## A lower bound on the pressure response

Demand $|v|^2=q\gamma u^2$, $\gamma>0$ constant, on an open set of endpoint states for all independent rates. The same result follows for rates in an open cone by the polynomial identity. Setting $u=0$ gives $c=0$, hence

$$
v=k u,\quad k=(I-S)^{-1}X_\phi,\quad |k|^2=q\gamma,\quad
P_h=p u,\quad F_h=-\gamma u-3Hp .
$$

Since $\Omega=d\alpha$ is closed and $c$ vanishes on the open set, its $(q,w_i,w_j)$ and $(q,w_i,\phi)$ components give

$$
\partial_q S=0,\qquad \partial_q X_\phi=\nabla_w p .
$$

Differentiate the squared norm at fixed $w,\phi$. Then

$$
\gamma=2[(I+S)^{-1}k]\cdot\nabla_w p,\qquad
\boxed{\|\nabla_w p\|\ge \tfrac12\sqrt{\gamma/q}} .
$$

This rules out an identically pressure-free endpoint in this class. The derivative is of $p=\partial P_h/\partial u$ at fixed state. The pressure itself vanishes at rest. In the normalized endpoint coordinates $w/\sqrt q$ the lower bound is $\sqrt\gamma/2$ at fixed $q$. The norm refers to the canonical wave normalization above.

Zero pressure for all endpoint states would allow a different law. If $q\gamma$ is independent of $q$, a constant endpoint coupling can realize a constant *comoving* friction coefficient. For instance $-w\dot\phi$ gives $\gamma=1/q$. For a general positive $\gamma(q)$ the right side of the bound becomes $|\partial_q(q\gamma)|/(2\sqrt{q\gamma})$.

## A realization attaining the bound

For one line choose the orientation $k=-\sqrt{q\gamma}$. Then $p=-\sqrt\gamma\,w/(2\sqrt q)+p_0(q,\phi)$. The contact contribution $p_0$ is genuine freedom, since adding $f(q,\phi)\dot\phi$ contributes $f_{,q}$. It could be chosen to cancel the pressure on a particular history. We fix it by requiring $p=0$ at $w=0$. Take $\gamma=1$ as in the earlier calculations. A representative is

$$
L_h=-\sqrt q\,w\dot\phi,\qquad M=-w/\sqrt q,\qquad M_{\rm initial}=0 .
$$

Its covariant interaction density is $-\sqrt n\, w\,\mathcal D\phi$ with the same current as the first bath. In particular, varying at fixed endpoint gives

$$
\dot w=-\sqrt q\,u,\qquad
\dot M=u-\tfrac32 H M,\qquad
P_h=\tfrac12 M u,\qquad
F_h=\frac{1}{q}\frac{d(\sqrt q\,w)}{d\tau}=-u-\tfrac32 HM .
$$

The new terms cancel in $uF_h+3HP_h=-u^2$. Changing only the friction force or only the pressure spoils energy conservation. The endpoint remembers the weighted field motion through $M(\tau)=q(\tau)^{-1/2}\int^\tau\sqrt{q(t)}\,u(t)\,dt$. Thus the same heating *law* can produce a different history of $u$ and of the heat itself.

Both lines are attached to the same labels in this example. The [transverse coefficient](CURRENT.md) becomes $\mathcal K=4(r_w+r_h)/3+P+P_h$. The heat carrier has no mirror. Only the original reservoir reflects. The term “heat” names the energy channel of the old equations. This is coherent propagation, with no assumption of thermalization.

As a check, on a prescribed background with constant $\theta=3H>0$, retain only the quadratic scalar potential and this heat coupling. For $x=\phi-\phi_*$ the derivative of $(u^2+m^2x^2)/2+\theta M^2/4$ is $-(\theta+1)u^2-\theta^2 M^2/4$. A nonzero derivative of the pressure coefficient is compatible with a stable silent state in this restricted example.

## Limits

The obstruction relies on outgoing, canonically normalized free radiation lines, an open set of states and a first-order endpoint action. It says nothing universal about dissipative media with additional variables, noise, other impedance laws or a bath with incoming waves. It does not fix the first reservoir's coupling $g$. Neither the current nor the heat carrier has been identified with microscopic matter. [Symbolic checks](check_material.py) verify the signs and a two-line identity. [Numerical comparisons](HISTORIES.md) test the specific one-line choice.
