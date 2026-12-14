# The static wave energy can grow or shrink

For each [dust continuation](DUST.md) of a launch in the [first-turn theorem](../../checkpoint_2026_12_13/bath/TURN.md) and each fixed tensor order $\ell\ge2$, there are smooth compact initial packets with
$$
\frac{\mathcal E(T_b)}{\mathcal E(0)}>1.023
\quad\text{and other packets with}\quad
\frac{\mathcal E(T_b)}{\mathcal E(0)}<0.991 .
$$
Here $T=0$ is reception of the last ray and $T_b$ the first radius minimum in **exterior static time**. The energy $\mathcal E$ adds the two static energies in their specified clock normalizations. The growing packet starts and ends predominantly on the **same** side of the donor. These examples require free initial tensor data. They show finite amplification can coexist with a uniform upper bound. They give no instability rate or gravitational backreaction.

## Where the energy changes

Use the [transmission and wall equations](JUNCTION.md), with $L=\ell(\ell+2)$, $W=r^3$, $V=F_j L/r^2$, $p=h_{T_j}$, $q=h_{x_j}$ in each region. Integrate $E=W(p^2+q^2+Vh^2)/2$ in $x_j$ over the two pieces of a slice at paired times $T_i(T),T$. Pair the clocks at the donor. With $P=Wp q$, $\partial_{T_j} E=\partial_{x_j}P$. At the upper endpoint of a radial interval moving with proper radial velocity $d$ and $\beta^2=F_j+d^2$, the contribution per unit proper time is
$$
\frac{\beta P+d E}{F_j}
= W\left[\beta D B-\frac d2(D^2+B^2-Lh^2/r^2)\right],
$$
where $D$ is the derivative along the trajectory and $B$ along its unit normal toward increasing radius. At the lower endpoint subtract this expression.

Consequently the donor contributes $R^3(\beta_i-\beta_o)D B=2mR D B$ per unit donor time. The outside-minus-inside jump has the opposite sign. The wall contributes $\dot a\,a^3(Lh_b^2/a^2-D_b^2)/2$ per unit wall proper time, since $B_b=0$. Both terms have indefinite sign. The static time generators differ at the donor. The donor term is absent for a multiplier matched in the donor frame.

## A controlled narrow-packet limit

Define inward and outward derivatives
$$
A=\sqrt W(p+q),\qquad G=\sqrt W(p-q).
$$
For $C=W_{x_j}/(2W)$ the exact equations are
$$
(\partial_{T_j}-\partial_{x_j})A=-C G-\sqrt W V h,\qquad
(\partial_{T_j}+\partial_{x_j})G=C A-\sqrt W V h .
$$
The traces are $\sqrt W(\beta-d)(D+B)$ and $\sqrt W(\beta+d)(D-B)$, respectively. Thus an inward ray transmits from $o$ to $i$, an outward ray from $i$ to $o$, and an outward ray reflects into an inward ray at the wall. In that order the exact interface factors on the transported derivatives are
$$
g_{\rm in}=\frac{\beta_i-R'}{\beta_o-R'},\qquad
g_{\rm out}=\frac{\beta_o+R'}{\beta_i+R'},\qquad
g_{\rm wall}=\frac{1-v}{1+v},\qquad v=\frac{H}{1+e}.
$$
In particular no opposite direction is forced by the donor jump in these variables. Curvature can still scatter the wave in the bulk.

For a single interaction the limiting **energy** factor is $g$, despite the derivative amplitude being multiplied by $g$. Indeed the derivatives of the ray labels $T_j\pm x_j$ along the interface are $1/(\beta\mp d)$ in proper time. The packet width is therefore multiplied by $1/g$. The kinetic and gradient energy density is $(A^2+G^2)/4$. Successive factors multiply along the central ray.

Here are details justifying the limit. Initialize inside the donor, away from either boundary, with $h=\sqrt{\epsilon}\,\psi((x_i-x_*)/\epsilon)$ for a nonzero smooth compactly supported $\psi$, $p=-q$. These data have zero traces near the interfaces and satisfy their compatibility conditions. The initial energy tends to $W(x_*)\int(\psi')^2>0$. Fix a finite interval through $T_b$ with the pulse center separated from both interfaces at the endpoints. As shown below the entire wave stays away from the regular center. On the compact propagation region the coefficients, clock conversions and ray-label derivatives and their reciprocals where used are bounded. A transmitted principal ray can meet the wall once and pass back through the donor. Its inward portion cannot catch a second interface before the endpoint.

Transport $(A_0,G_0)$ from the same data omitting the right sides of the two equations, keeping the exact interface factors. The transported pulse has height $O(\epsilon^{-1/2})$ and width $O(\epsilon)$ on every slice, including the two segments present during a crossing. Its integral along a characteristic of **opposite** direction on each segment is $O(\sqrt\epsilon)$ by transversality. The same bound holds for its spatial $L^1$ norm. For $M(T)$ the maximum derivative error in $A,G$ on a slice, spatial integration of $q$ from the quiet inner region, using continuity of $h$, gives $\sup |h|\le C_1(\sqrt\epsilon+M(T))$. Integration along the characteristics, with the bounded matching factors, now gives
$$
M(T)\le C_2\left(\sqrt\epsilon+\int_0^T M(z)\,dz\right).
$$
The same integral equations on short time strips give local propagation by iteration, with the interface traces determining the incoming characteristics. Equivalently, one may iterate with $h$ recovered by spatial integration from a quiet inner cutoff. The transport equations imply $q_{T_j}=p_{x_j}$, so the recovered field has derivative $p$ on the inside. Equality of $D$ at the interface gives this same relation on the outside. The cutoff can lie strictly below the forward support for the entire calculation. Smooth data here are understood piecewise across the donor. Gronwall gives derivative errors $O(\sqrt\epsilon)$ and integrated energy error $O(\epsilon)$ by the spatial $L^1$ estimate. Smooth variation of label derivatives and matching factors across the pulse gives the stated product limit. The constants may depend on $\ell$ and the trajectory. This proof takes the width to zero for fixed angular order and fixed interaction events strictly outside the horizon. Each packet can be rescaled to arbitrarily small linear amplitude.

## Why an inward packet cannot return from the center by the turn

By the [launch bounds](../../checkpoint_2026_12_12/coherent/ANGLES.md), $9.391<\mu<9.402$, $0.489<m<0.490$ and $4.6931<R_{\rm last}<4.6966$. Write $r_h$ for the outer horizon radius of the Schwarzschild–AdS metric. Until the first turn $1.6<r_h<R<4.697$ with
$$
\beta_i=\mu/(4m)+m/R^2>k=4.81,\qquad
0<\beta_o=\mu/(4m)-m/R^2<4.79,\qquad
R'=-\sqrt{\beta_i^2-1-R^2}.
$$
Indeed the negative branch persists, and $|dR/dT|<F_o$ prevents reaching $r_h$ in finite $T$. Also $w=R'/\beta_o<-0.05$ while $v\ge-0.017$, so the exterior tortoise gap increases. In $x_i=\arctan r$ the total elapsed interior time is bounded by
$$
\int_{r_h}^{R_{\rm last}}\frac{\beta_i\,dr}{(1+r^2)\sqrt{\beta_i^2-1-r^2}}
\le\left[\arctan\frac{k r}{\sqrt{k^2-1-r^2}}\right]_{r_h}^{R_{\rm last}}
<\frac{\pi}{2}-\arctan r_h<\arctan r_h .
$$
In fact $\Delta T_i<\tfrac12\arctan r_h$. The integrand decreases with $\beta_i$. Put $z(r)=\sqrt{k^2-1-r^2}/(k r)$. Since $r_h>1.613$, $z(r_h)<0.570$ and $z(R_{\rm last})>0.012$, the tangent of the primitive difference is at most
$$
\frac{0.570-0.012}{1+0.570(0.012)}<0.555<
\frac{1.613}{1+\sqrt{1+1.613^2}} .
$$
All angles compared are within $(0,\pi/2)$. To cross outward at a prescribed $T_*\in(0,T_b)$, choose $x_*=\arctan R(T_*)-T_i(T_*)$, with $T_i(0)=0$. This lies strictly inside the initial donor and is greater than the entire remaining interior time at launch. Even inward tails from sufficiently narrow initial packets cannot reach the center before the turn. After crossing inward at the donor a principal ray also stays ahead of the timelike donor.

## Examples

Choose the first outward crossing at $T_*=0.00005$. On $4.68<R<4.697$ one has $4.76<\beta_o$, $\beta_i<4.83$, $|R'|<0.67$ and $|w|<0.15$. The last ray traveled for less than $0.0069/22<0.000314$ in exterior time since $22<F_o<23$ on $[4.68,4.7]$. The same interval for $R$ holds through $T=0.001$ as $|dR/dT|\le23(0.15)$. The wall time then remains below 0.005 because $dt/dT=F_o/[a(1+e)]<5$ in the short box. The bound $\dot H\le1/4.69^2$ gives $v<-0.013$ throughout.

The gap at $T=0$ is below $1.15(0.000314)$ since the donor moves inward after the last emission. Thereafter its growth rate is below 0.15. The ray meets the inward-moving wall before $T=0.00042$ and re-enters the donor before $T=0.001$ because the return closing speed exceeds 0.85. With $0.0443<2m/R^2<0.0448$ throughout these events the limiting energy ratio obeys
$$
g_{\rm out}g_{\rm wall}g_{\rm in}>
\left(1-\frac{0.0448}{4.81-0.67}\right)
\frac{1.013}{0.987}
\left(1+\frac{0.0443}{4.79+0.67}\right)>1.023 .
$$
The strict margin yields examples of finite positive width.

Instead choose $T_*<T_b$ sufficiently close to the turn that the outgoing packet has crossed the donor but has yet to reach the wall at $T_b$. Then the limiting ratio is $g_{\rm out}<1-0.0443/4.80<0.991$ because $\beta_i+R'=(1+R^2)/(\beta_i-R')<4.80$. These data probe two different static clocks. In the formal limit of transmission events approaching the future horizon, $\beta_o+R'\to0$, so the outward static-energy factor tends to zero, whereas the inward factor tends to $1+(2m/r_h^2)/(2\beta_o(r_h))$. The comoving derivatives remain matched. This redshift comparison does not imply absorption at the dust layer.

The [symbolic and rational checks](check_diagnostic.py) verify the transport identities, flux signs, clock primitive and numerical inequalities. The packet argument is analytic.
