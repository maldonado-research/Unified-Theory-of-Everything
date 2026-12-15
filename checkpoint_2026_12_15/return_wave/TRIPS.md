# How many times can a signal visit the donor?

**At most 19 complete trips from the receiving wall to the donor and back fit along one causal chain from cutoff through the first turn.** This is an upper bound for the pressureless donor continuation, uniform over the two-mode launch angles under the [first-turn bounds][turn]. For immediate radial replies the separation of arrival times on the wall is more than 1.1277 times the corresponding separation of send times. The statements concern the unperturbed geometry used for linear waves. A single contact could give a tail of arbitrary duration. The bound counts successive full traversals. It places no limit on separate peaks, backscattering in the annulus or the number of signals launched independently.

## Clock comparison

Use the [dust and wall clocks][paths] after the final direct pulse. Write $x'(r)=1/F_o(r)$, $F_o=1+r^2-\mu/r^2$, $U=T-x$, $V=T+x$. Subscripts $d$ and $w$ denote donor and wall. Write $R$ for donor radius, $\sigma$ for donor proper time and $t$ for wall proper time since cutoff. Set
$$
 \beta_{i,o}=\mu/(4m)\pm m/R^2,\quad
 k=-dR/d\sigma=\sqrt{\beta_i^2-1-R^2},\quad
 \frac{dU_d}{dV_d}=\frac{\beta_o+k}{\beta_o-k}.
$$
Here $m$ is the constant donor rest energy. The wall radius $a$, energy $e$ and expansion $H$ obey
$$
 \dot V_w=\frac{1}{a(1+e-H)},\qquad
 \dot U_w=\frac{1}{a(1+e+H)}.
$$

At last emission the [launch calculation][angles] gives $k=\sqrt{1+R^2}(1/b-b)/2$ with $\sqrt{1+R^2}>4.7984$, $b<0.90356(1.000001)$, hence $k>0.487$. This $k$ denotes inward speed, distinct from the launch paper's exponential variable. As $R$ decreases, $k$ increases. Until the horizon, $4.59<\beta_o<4.79$ and $\beta_i>4.82$ by the mass and radius bounds in [the path calculation][paths].

For wall send and return times $s$ and $r$ along radial null paths with immediate reply, $V_w(s)=V_d$ and $U_w(r)=U_d$ at the same donor event. Differentiation gives
$$
 \frac{dr}{ds}
 =\frac{a(r)[1+e(r)+H(r)]}{a(s)[1+e(s)-H(s)]}
 \frac{\beta_o+k}{\beta_o-k}
 >\frac{4.542(0.983)}{4.7(1.033)}
 \frac{4.79+0.487}{4.79-0.487}>1.1277 .
$$
We used $4.542<a\le4.7$, $0\le e<0.016$, $-0.017<H\le0$. The inequality also holds for the ratio of finite time differences by integration. It applies to the earliest radial response map. Frequency filtering or a delay at the donor can move actual peaks.

## Iterating the causal bound

Measure advanced time by $y=V-V_{\rm last}$, taking last emission at the donor as origin. With $R_{\rm last}<4.6966$, the direct ray received at wall cutoff has $U_w(0)=U_{\rm last}$ and
$$
 y_0=2[x(a(0))-x(R_{\rm last})]>\frac{2(4.6994-4.6966)}{23.09}>0.0002425 .
$$
Indeed the [first-light radius][start] exceeds 4.699999. During loading $\dot e=j^2-4He\ge0$, so $e<0.01303$ from the cutoff value. The [launch bounds][angles] give $1-(1+e+H)<0.00051$ and duration below 0.00882. Thus the radius loss is below $4.7(0.01303+0.00051)0.00882$, giving $a(0)>4.6994$. Also $F_o\le 23.09$ on the radial interval.

On the donor
$$
 \frac{dk}{dy}=(R+2m\beta_i/R^3)(\beta_o+k).
$$
For $k$ in $[0.487,1]$, $[1,2]$, $[2,3]$, respectively, $R^2=\beta_i^2-1-k^2$ gives $R>4.60,4.26,3.63$, respectively. Each interval gives $dk/dy>23$. Hence $k\ge\min(3,0.487+23y)$. The [horizon estimate][paths] gives $y_h<0.1625$.

Suppose a wall send event has $y\ge q$ with $0.487+23q<3$. Any donor contact must have $y_d\ge q$, and the retarded coordinate of a reply reaching the wall must be at least that of the donor at $q$. Both follow from monotonicity of exterior null coordinates and the timelike donor trajectory, even allowing a causal delay inside. On the wall $dV_w/dU_w\ge0.983/1.017$. Integrate $dU_d/dV_d$ from zero to $q$, bounding $\beta_o$ above by $4.79$ and $k$ below by $0.487+23y$. The next wall reading therefore exceeds
$$
 0.0002425+\frac{983}{1017}\left[\frac{9.58}{23}[-\log(1-z)]-q\right],
 \qquad z=\frac{23q}{4.303}.
$$

Start at $q_0=0.0002425$. Replace the negative log by the lower sum $\sum_{j=1}^4 z^j/j$ and round each new lower bound down to ten decimal places. The [rational checker](check_related.py) gives $q_{18}=0.0899341534$, $q_{19}=0.1736439191$. All inputs through $q_{18}$ satisfy the speed condition. After 19 completed trips the next departure must already lie beyond $y_h$, so no twentieth trip can finish. The count need not be attainable.

For the comparison with HDblast and other projects see [Related studies](RELATED.md).

[angles]: ../../checkpoint_2026_12_12/coherent/ANGLES.md
[start]: ../../checkpoint_2026_12_12/drive/GEOMETRY.md
[turn]: ../../checkpoint_2026_12_13/bath/TURN.md
[paths]: ../../checkpoint_2026_12_14/tensor/PATHS.md
