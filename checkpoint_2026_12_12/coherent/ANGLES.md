# Radiation launch endpoints for the entire angle circle

Use the [homogeneous launch](../drive/GEOMETRY.md) with both coherent and bath energy exerting radiation pressure. Let $s$ be donor time, $d=4\pi/\omega$ its duration, $t$ wall time from first light and $T$ the cutoff. Set $E=a^4 e$ and $B=1+e+H$ on the wall. For every initial donor position of unit norm with zero initial velocities, the following enclosures hold independently of the capture law.

| Quantity at cutoff | Strict lower bound | Strict upper bound |
|---|---:|---:|
| Bulk mass $\mu$ | 9.391 | 9.402 |
| Duration $T$ | 0.0079 | 0.00882 |
| $B$ | 0.99955 | 0.99960 |
| Total comoving energy $E$ | 6.344 | 6.3524 |
| Density $e$ | 0.01300 | 0.01303 |
| Expansion $H$ | −0.01348 | −0.01340 |

The [exact checker](check_angles.py) uses the rational constants of the launch. It builds on the [geometry estimates](../drive/check_geometry.py) and the [donor propagator bound](CONTROL.md). No fitted angle grid or numerical time integration enters the estimates.

## Endpoint of the two-mode donor

Write $w'=Lw$ and $z=|w|^2$ as in the launch enclosure, with prime denoting $d/ds$. The propagator estimate gives $z(d)<10^{-6}$. To complement the upper bound on integrated state norm, the checker supplies a symmetric rational matrix $P$ and verifies
$$
I+L^TP+PL>0,\qquad P<0.002I,\qquad P_{XX}>0.000603 I_2 .
$$
The last block acts on the initial positions. Integrating $(w^TPw)'\ge-z$ gives
$$
0.0006<0.000603-0.002\times10^{-6}
\le\int_0^d z(s)\,ds<0.00102.
$$
The upper bound comes from the earlier Lyapunov estimate.

Let $D_R=\sqrt{1+R^2}$, $k=\exp(\lambda)/2$ and $b=k(1+z)$. The outward root of the initial mass equation gives $0.9109<k(0)<0.91091$. Also $0.00831<d<0.00832$ and
$$
0.98<R/D_R+E_0/R^3\le -\lambda'<1.3 .
$$
Here $\beta_R=D_R(b+1/b)/2\ge D_R$, $m=E_0(1+z)/2$ and $-\lambda'=R\beta_R/D_R^2+2m/R^3$. Thus $0.901<k<0.91091$ throughout and $k(d)<0.90356$ by $e^x\ge 1+x$. The earlier bounds $R'>-0.54$ and $R<4.698564$ give $4.69<R<4.699$ and $4.796<D_R<4.804$ throughout.

For sharper endpoint control, evaluate $b-1/b$ with $k$ replaced by each endpoint of its range. At either constant $k$,
$$
b-1/b=k-1/k+z\left(k+\frac{1}{k(1+z)}\right).
$$
The constant is negative. In $R'=D_R(b-1/b)/2$ bound its multiplier and the positive term's multiplier separately, using the looser $4.78<D_R<4.82$ and $1/2\le1/(1+z)\le1$. Integrating with the two bounds on $\int z$ yields
$$
4.6931<R(d)<4.6966,\qquad 4.7984<D_R(d)<4.8019 .
$$
Since $0.901<b(d)<0.90356(1.000001)<1$, $b+1/b$ is decreasing throughout this final interval. Substitution into $\mu=4m(\beta_R-m/R^2)$ gives the mass bracket in the table.

## Duration and wall variables

For the time delay $\tau_*$ before first light, the radial integral is at least $(4.7-R_0)/22.09$. Its equal wall integral is at most $\tau_* 4.7/(22.09-0.0011^2-0.0011)$ by the earlier upper bound $\tau_*<0.0011$. Hence $\tau_*>0.000995$ and
$$
0.000045<1-B(0)=-H(0)<0.00005 .
$$
The [radiation identity](CONTROL.md) $\dot B=-a^{-2}-2(B-1)^2$ with $|B-1|<0.017$ and $T<0.01$ first gives $0<1-B<0.00051$. Now
$$
\frac{dt}{ds}=\frac{aB}{(D_R k-E_0/R^2)(1+z)},\qquad
1-z\le\frac1{1+z}\le1-\frac z2.
$$
Integrate using $4.699<a\le4.7$ and the bounds above. This gives $0.0079<T<0.00882$. Reinserting this interval and $|B-1|<0.00051$ into the radiation identity yields $0.00040<1-B(T)<0.00045$.

Finally $\dot\mu=-2B\dot E$ with $\dot E=J^2\ge0$, $\mu(0)=22.09$ and $E(0)=0$. Since $B$ decreases from below one,
$$
\frac{22.09-9.402}{2}<E(T)<\frac{22.09-9.391}{2(0.99955)} .
$$
Divide by $a(T)^4$ for density and use $H=B-1-e$ for the expansion rate. The bounds concern radiation loading only. Any different pressure history during the pulse would require new wall estimates.
