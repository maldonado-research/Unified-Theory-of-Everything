# From the end of the shoulder to recollapse

The autonomous receiver can leave the shoulder in a different state from the [timed receiver](../coherent/TURN.md). Here we give bounds that tolerate a faster contraction. They recover the long expansion and finite maximum under the same isolated homogeneous shell equations. The proof also checks that the local coupling cannot switch back on during the later contraction down to $a=\sqrt{2\mu}$.

Suppose the shell has contracted from cutoff through the far end of the shoulder, reaching it by $t=0.044$ in wall time from cutoff. Write $u=\dot\phi$, $A=e-V$ and $h=-H$. At that endpoint assume
$$
4.69<a\le4.7,\quad 0<u<0.028,\quad A<0.00037,\quad
9.391<\mu<9.402
$$
and one of the following bounds on $h$. The [mass interval](../coherent/ANGLES.md) is inherited from the radiation launch. The remaining columns give consequences, with $t_b$ measured from cutoff.

| Initial contraction | Cells | $t_b$ at most | Radius $a_b$ above | $\dot H$ at the turn above |
|---|---:|---:|---:|---:|
| $0<h\le0.0149$ | 228 | 4.604 | 4.54965 | 0.00242 |
| $0<h\le0.0153$ | 247 | 4.984 | 4.53760 | 0.00218 |
| $0<h\le0.0155$ | 258 | 5.204 | 4.53093 | 0.00204 |

## Why the same evolution applies

Use $D$ for the receiver's dissipated storage energy density and $q=\phi_*-\phi$ for distance to the potential minimum. On the far quadratic branch, $V=m^2q^2/2$, $m^2=0.0025$. The local transfer coupling vanishes here. With no new input and damping 8, the total radiation-like density $R=D+\rho+x^2/2$ satisfies
$$
\dot R=8u^2-4HR,\qquad
\dot u=m^2q-(8+3H)u,\qquad
\dot q=-u .
$$
The storage loss cancels between $x^2/2$ and $D$. Thus $A=R+u^2/2$ and the equations for $a,H,e$ are exactly those of the [earlier calculation](../coherent/LATE.md), with constant $\mu$. We first work while the field remains on this branch. We check that condition at each stage.

## Reaching the first turn

Apply the [post-shoulder comparison](../coherent/TURN.md) from the new endpoints. Let $b$ be a lower bound for $a$ and $l,U,P$ upper bounds for $h,u,A$. Start at $b=4.69$, $U=0.028$, $P=0.00037$ with $l$ from the chosen row. Take $\Delta=0.02$ and form
$$
b_1=b-4.7l\Delta,\qquad
P_1=\frac{P+\Delta(lU^2+0.008U)}{1-4l\Delta},\qquad
M=b_1^{-2}-2(9.402)b_1^{-4}-1.016(4P_1+U^2).
$$
On each cell until the turn, provisionally take $\dot H>0$. The bounds on $l$ give $8-3l>7.95$, so $\dot u\le0.008-7.95u$. While $q>0$ the force points toward positive $u$ at zero. Integrated over at most $5.16$ units after the shoulder, the displacement is at most
$$
\frac{0.028+0.008(5.16)}{7.95}<0.009 .
$$
Since $q$ starts at $\sqrt{2(0.01272)/m^2}-0.00003/2$, this keeps $3.17<q<3.2$. These bounds hold up to any proposed first exit, ruling out an earlier loss of the quadratic branch.

The same cell argument now bounds $a$ from below by $b_1$ and $A$ from above by $P_1$. In every row the [checker](check_return.py) finds $P_1<0.000505$, $e<0.016$ and $\dot H\ge M$ above the stated positive limit. This closes the provisional assumption. Use the updates $b,P\gets b_1,P_1$ and
$$
l\gets l-\Delta M,\qquad U\gets\frac{U+0.008\Delta}{1+7.95\Delta},
$$
rounding outward at $10^{-12}$. The negative final upper bound on $h$ forces a first zero within the displayed time.

## Continuing the estimates past the turn

Put $s=t-t_b$, $N(s)=\log[a(s)/a_b]$ and let $s_m$ denote the next zero of $H$. For every row,
$$
\boxed{N(18000)>495,\qquad 980<N(s_m)<1112,\qquad
\exp(849)<s_m<\exp(1113).}
$$

Here are the changes needed to apply the earlier proofs to all three rows.

1. **Expansion.** At the turn $a_b>4.53$, $A_b<0.000505$, $0<u<0.028$ and $3.17<q<3.2$. The ratio $u/q$ remains in $(0,0.01)$ throughout expansion by the [same inward derivative test](../coherent/EXPANSION.md), keeping $q>0$ and decreasing at finite times. In the radius range $[4.53,10]$, the geometric term $a^{-2}-2\mu a^{-4}$ exceeds $0.00407$ by checking both endpoints with $\mu=9.402$. The smaller initial $A_b$ compensates for this lower geometric estimate. Integrating $u\le0.001+0.028\exp(-8s)$ now gives $A<0.000533+0.000008s$. Hence the previous lower bounds on $\dot H$ still hold, namely $0.001$ for $s\le1$ and $0.00185-0.000033s$ for $1\le s\le36$ while $a\le10$. Since $4.53\exp(0.8771)>10$, arrival occurs before $s=36$. All later comparisons in that proof hold with the improved $A$ bound, including accelerated expansion through $s=18000$.
2. **Maximum.** In the [finite maximum argument](../coherent/LATE.md) we still have $a_b^2>2\mu$ and $a_b\le4.7$. The upper bound on $N(s_m)$ uses $35+144<9(4.53)^2$. The proof of a downward crossing applies unchanged.
3. **Accumulated growth.** In the [lower bounds](../coherent/BOUNDS.md) the field estimate uses only $q_b>3.17$. The heat and lifetime comparisons hold with $4.53$ in place of $4.56$, since $4(0.01)(0.00029)(4.53)>\exp(-10)$ and $[4.53^2\exp(1960)-35]/[24\exp(0.322/0.00029)]>\exp(849)$.

## Why the local coupling stays off during recollapse

The scalar is extremely close to its minimum at the maximum radius. Write $E_\phi=V+u^2/2$. From the ratio comparison in the maximum argument, $u/q<0.0004$ and $q(s_m)<3.2\exp[-0.00029(s_m-1)]$. Since $s_m>\exp(849)>2^{25}$, this gives
$$
E_\phi(s_m)<\exp(-10000).
$$
During contraction on the quadratic branch,
$$
\dot E_\phi=-(3H+8)u^2\le-6HE_\phi .
$$
Therefore $E_\phi\le E_\phi(s_m)[a(s_m)/a]^6$. Down to $a=\sqrt{2\mu}$ the radius ratio is below $\exp(1113)$ by the upper bound on $N(s_m)$. Thus $E_\phi<\exp(-3322)<0.01$ throughout this range. The potential at the shoulder end exceeds $0.01$, excluding a first return there. This argument also permits a crossing of the potential minimum.

Consequently no restart of local transfer occurs and the [contraction argument](../coherent/LATE.md) applies down to $a=\sqrt{2\mu}$, reached in finite further time with no second turn. We make no claim beyond that radius. All results depend on continuing the isolated material equations without new radiation or bulk interactions. The bounds are in dimensionless model units, without observational calibration.
