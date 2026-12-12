# The same material from first light onward

The [preceding test](../compression/TRANSFER.md) could not turn the outgoing material into its finite-response replacement at fixed energy while keeping both pressure and force continuous at the sampled inputs. Here the pulse encounters the replacement material from the outset. There is no time at which we convert one set of material equations into the other. The incident source itself has a cutoff inherited from the launcher.

## Power and signed amplitude

Use the [HDblast pulse and geometry](../wave_capture/NUMERICS.md) and the [local material](../compression/RESPONSE.md). A dot is a wall proper-time derivative. Units are dimensionless. The light speed on the wall is one. The local incoming amplitude is $j$ and its power density is $j^2$. The donor supplies its sign as an extra assumption. Gravity alone does not supply the sign. Assume normal incidence, no tangential momentum input in the background, full retention of the incident energy and no subsequent return. There is no mirror.

For radius $a$, expansion $H=\dot a/a$, scalar $\phi$ with $u=\dot\phi$, material density $r$ and memory $A,D,M$, set

$$
\begin{gathered}
\theta=3H,\quad B'=b,\quad B(0)=0,\quad
d=D-g,\quad C=(B+D)/2-g,\quad
G=b(D-B)/2-g'(A+D-B)+M/2,\\
h=(C,G,0)^T,\quad q=(b,0,1)^T,\quad
N^2=\delta^2+|h|^2+|d h_{,D}|^2+|(M/2)h_{,M}|^2,\quad f=\epsilon\sqrt r/N,\\
R=\begin{pmatrix}1&0&0\\0&1&1\\0&-1&0\end{pmatrix}.
\end{gathered}
$$

Use the [earlier functions](../wave_capture/simulate.py) for $b,V,g$. Use $g=0$ in the numerical tests, $\epsilon=1/32$, $\delta=10^{-3}$. The stored density in a three-component response $x$ is $|x|^2/2$. Define $\rho=r-|x|^2/2$. The material pressure and the entire force on the scalar are

$$
p=r/3+P,\quad P=-fh\cdot x,\quad K=r+p,\qquad F=-fq\cdot x .
$$

With $v$ a fixed unit or shorter vector in the first two response directions, take

$$
\begin{aligned}
\dot x&=f(h\theta+qu-2jv)-f^2Rx-2Hx,\\
\dot r&=j^2-K\theta-Fu,\qquad
\dot D=j-\theta d,\quad \dot A=j,\quad\dot M=u-\theta M/2,\\
\dot u&=F-V'(\phi)-\theta u,\qquad
e=V(\phi)+u^2/2+r,\\
\dot H&=a^{-2}-2\mu a^{-4}-3(1+e)(u^2+K)-j^2,\qquad
\dot\mu=-2a^4(1+e+H)j^2.
\end{aligned}
$$

The scalar receives no second drive or separate friction. Initialize all energies, response and memories to zero at first light on the arriving contracting vacuum branch. Follow the [donor clock](GEOMETRY.md) until donor time $4\pi/\omega$ and put $j=0$ thereafter. This cutoff leaves the state, material pressure and scalar force continuous. Explicit flux terms in $\dot H,\dot r,\dot\mu$ can jump. No conclusion about a smooth microscopic source cutoff follows.

## Why this drive?

The wall energy equation is $\dot e+3H(u^2+K)=j^2$. It preserves the constraint $H^2=e(2+e)+\mu/a^4-1/a^2$ when combined with the two gravity equations. The energy received by the wall is counted once. To see where it goes, let $x_\parallel=(x_1,x_2,0)^T$. Then

$$
a^{-4}\frac{d}{dt}(a^4\rho)
=j^2+2fj\,v\cdot x+f^2(x_1^2+x_2^2)
=|f x_\parallel+jv|^2+(1-|v|^2)j^2 .
$$

Within this linear input ansatz these conditions on $v$ are necessary and sufficient for nonnegative bath production for every state and amplitude. To test necessity, fix $r>0$ and take small $x$ along the third axis. A nonzero $v_3$ gives a negative minimum over $j$. With $v_3=0$ take small $x$ parallel to $v$ and minimize again. Sufficiency follows by the square. The comoving bath energy $S=a^4\rho$ is monotone. The first square describes energy deposited internally. A wave departing into the exterior would change the mass and energy equations.

To select the direction, freeze the coefficients at a positive-density resting state and write $L=(h\ q)$. The infinitesimal stationary response of $(P,F)^T$ is

$$
-L^T R^{-1}L(\theta,u)^T+2jL^T R^{-1}v .
$$

The earlier [two-wave material](../material/HEAT.md) with [incident wave](../wave_capture/WALL.md) has the same rate matrix and the direct coefficients $(2C,2b)^T$. For any $v=(v_1,v_2,0)^T$, $R^{-1}v=(v_1,0,v_2)^T$. Matching at all states including $C\ne0$ selects **$v=(1,0,0)^T$ uniquely in this class**. This is the direction simulated here. It also gives the familiar passive single-mode input equation when expansion and other couplings are suppressed, as [compared with the literature](SOURCES.md).

This is an infinitesimal constitutive comparison with state variables held fixed. It is not a claim that memory stays fixed under a sustained input. Real pulses probe a finite frequency range. The selected drive and the pressure bound keep the material’s energy accounting explicit, but they have no unique derivation from microscopic physics.

## What carries over to nonuniform media?

For an externally specified, derivative-free source on a prescribed metric, write the added material four-force as $J_\nu$ with $-U^\nu J_\nu=j^2$ and vanishing spatial projection in the homogeneous rest frame. Such forcing and the new memory sources are of lower differential order. Including $A$ as an advected variable adds a zero to the compression vector, even if the pressure depends on $A$. The [positive-density characteristic argument](../compression/RESPONSE.md) therefore still applies on smooth branches, $0.20<c_m^2<0.47$ for the squared material speed. This statement is conditional on the source prescription. At zero density $K=0$. The [vacuum proof](VACUUM.md) concerns only the homogeneous initial-value problem. The spatial vacuum boundary, preparation of a synchronized incident signal and fully dynamical bulk perturbations remain open.
