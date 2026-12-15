# When the dust itself feels the wave

A scalar wave changes the geometry seen by the dust before it changes the comoving surface density at the same order. In the [marker example](RECEPTION.md) a seventh-power incident derivative gives an eighth-power comoving spatial potential and a **tenth-power comoving density** at the donor. The ninth-power reflected field can therefore begin while the density difference remains of higher order.

Use the [moving donor equations](DONOR.md) in donor proper time. Write
$$
 B=\beta_o,\qquad C=\beta_i=B+d,\qquad d=2\rho,\quad
 T=C^2-B^2=\mu/R^4,\quad
 K=k^2/R^2,\quad W=(k^2-3)/R^2,\quad Q_o=W+6T,\quad Q_i=W .
$$
Here $Q_j=q_j/R^2$. Let $v=j/\rho$ for the shifted momentum $j$, so $v+p=J/\rho$ in the original zero-shift coordinates. Using the notation of the donor calculation, the two comoving observables are
$$
 \Psi_c=\psi_o-B\zeta-H(v+p),\qquad
 \Delta=\delta\rho-3HJ=-[Q(s-\beta y)]/6-T\zeta .
$$
Both are invariant under a common change of time slicing on the layer. Substituting $\zeta=-[\psi]/d$ cancels the explicit incident derivatives $I_o,I_i$ in both observables. They are rows acting on $X=(y_o,y_i,a,b,v)^t$.

## Density propagation

Use the two momentum and density conservation equations of the donor calculation. Put $Z=\dot\Delta+3H\Delta$. Direct substitution gives
$$
 \begin{aligned}
 Z&=3\rho\,\dot\Psi_c+KJ\\
  &=\frac H2(CQ_o y_o-BQ_i y_i)
       -\frac{B+C}{4}(W+6Cd)a+\frac d2[W+6C(B+C)]v .
 \end{aligned}
$$
To track the incident derivatives, write (6) of the donor calculation as $\dot X=A X+L I$ with columns of $L$ ordered outside, inside. For a row $E$ the derivative of $EX$ is $(\dot E+EA)X+ELI$. Let $P$ be the row for $\Psi_c$ and $E$ the displayed row for $Z$. Then
$$
 PL=-\frac K6(1,1),\qquad EL=0,\qquad
 (\dot E+EA)L=\frac{\rho W K}{3}(1,1).
$$
These identities follow from $h_o=12T/Q_o$, $h_i=0$ and
$\dot B=H(d-B)$, $\dot d=-3Hd$, $\dot W=-2HW$,
$\dot H=R^{-2}-2T+B(d-B)$, $R^{-2}=C^2-H^2-1$.
Thus the incident derivatives appear directly in $\dot\Psi_c$ and $\ddot Z$. Terms proportional to $X$ have one more time integral at the front.

## Leading signs

Suppose the initial state vanishes at first contact. With elapsed donor proper time $\tau$ write $I_o+I_i=c\,\tau^n+O(\tau^{n+1})$ with $c\ne0$ and $n$ a nonnegative integer. Assume each incident term is $O(\tau^n)$ and smooth from the right. Then $X=O(\tau^{n+1})$. Integrating with coefficients evaluated at contact gives
$$
 \boxed{\begin{aligned}
 \Psi_c&=-\frac{K c}{6(n+1)}\tau^{n+1}+O(\tau^{n+2}),\\
 \Delta&=\frac{\rho W K c}{3(n+1)(n+2)(n+3)}\tau^{n+3}
                   +O(\tau^{n+4}).
 \end{aligned}}
$$
The signs are opposite for $\ell\ge2$. For the marker front with quiet interior, $n=7$ and $c$ includes the $\sqrt R$ in the [incident derivative convention](DONOR.md). The [receiver calculation](RECEPTION.md) uses an unscaled ray derivative. The [symbolic checks](check_dust_response.py) verify both conservation forms and all three matrix identities. These local powers give no bound on amplification at later times.
