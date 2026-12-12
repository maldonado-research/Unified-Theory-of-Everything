# What material could implement the switch?

At zero reserved fraction, the two rate laws have the same energy and entropy balances. They differ in a reversible test. **The density-scaled rate permits a perfect-fluid interaction energy. The original rate fails the pressure test in that class.** Both still require assumptions about how the material is prepared, controlled and dissipated.

## A conserved density and two release laws

Use [the local equations](SPATIAL.md) with a dot denoting differentiation along the material velocity, expansion $\theta=3H$ in the homogeneous case, scalar speed $u=\dot\phi$ and radiation energy $R=x^2/2+D+\rho$. Write $b_0(\phi,D)$ for the unscaled coefficient there. Compare
$$
\dot n=-\theta n,\quad M=n^{2/3},\quad
X=x/M,\quad d=D/M^2,\quad r=\rho/M^2,
\qquad
b=b_0(\phi,D)\quad\text{or}\quad b=M b_0(\phi,d).
$$
Here $n$ is positive and normalized to 1 at $a=4.7$. Thus $M=(4.7/a)^2$ and $X=a^2 x/4.7^2$ in the shell. The scaled law uses local density instead of a global radius. It introduces a material marker with nonzero initial data even at zero excitation energy. There is no assigned rest energy or independent stress for this marker. These assumptions neither produce a physical constituent from vacuum nor define a unique velocity when $R=0$.

### Reversible test

Turn off the incident port, storage decay and scalar friction. Consider a time-independent algebraic perfect-fluid energy $R(n,\phi,\text{labels})$ with one conserved density, advected labels including $d,r$, a canonical scalar and no derivative coupling. At fixed labels the [fluid variational identities](SOURCES.md) give $p_R=nR_n-R$ and scalar force $-R_\phi$. Requiring $p_R=R/3$ on an open set gives $R=M^2 F(\phi,\text{labels})$. On a nonzero smooth branch, $X^2/2=F-d-r$ fixes $X$ independently of $n$. The force condition $-R_\phi=bx$ then requires $b/M$ independent of $n$ at fixed labels and field.

For the original rule this would require $2D\,\partial_D b_0=b_0$. On either constant part of the trigger the left side is zero even where the right side is positive. At the midpoint of the field ramp and the midpoint of the trigger the difference is $-6621.875$. The obstruction concerns a constitutive law over states, not a fit along a single trajectory. Other dynamical variables, stresses or derivative couplings can change the test.

### Construction for the scaled rule

Let $g(\phi,d)=\int_0^\phi b_0(v,d)\,dv$ and $A=X+g(\phi,d)$. The material energy
$$
R=M^2\left[\tfrac12(A-g)^2+d+r\right]
$$
has exactly $p_R=R/3$ and $-R_\phi=M x g_\phi=bx$ at fixed labels. The reversible equations give $\dot X=-g_\phi u$ and $\dot A=0$. In particular the field-only part of $g$ rises by $0.161$ across the ramp, independently of compression.

The full equations **must change the label** during writing and heating. With $C=2fj-f^2x-\lambda x$,
$$
\dot A=C/M+g_d\dot d,\qquad
\dot d=\lambda x^2/M^2,\qquad
\dot r=[(j-fx)^2+\gamma u^2]/M^2 .
$$
Holding $A$ fixed while changing $d$ would introduce work $-Mxg_d\dot d$ in addition to the intended transfers. The displayed correction cancels it. In particular $R_d$ at fixed $A$ is generally different from $R_d$ at fixed $X$. The latter is the derivative used for heat added at unchanged physical storage.

## Entropy and local dynamics

Assume separate internally equilibrated radiation baths with densities $v_i=D,\rho$, $v_i=\alpha_i T_i^4$, constants $\alpha_i>0$, entropy densities $s_i=4\alpha_i^{1/4}v_i^{3/4}/3$, one velocity and no entropy assigned to coherent motion or the incident drive. For either law,
$$
\begin{aligned}
e&=R+u^2/2+V,\qquad
\dot e+\theta(4R/3+u^2)=j^2,\\
\nabla_\mu[(s_D+s_\rho)U^\mu]
&=\frac{\lambda x^2}{T_D}
+\frac{(j-fx)^2+\gamma u^2}{T_\rho}\ge0 .
\end{aligned}
$$
The energy formula is homogeneous. The entropy formula holds locally at positive temperatures. At zero temperature use a comoving volume $\mathcal V$ with $\dot{\mathcal V}=\theta\mathcal V$. Then $\mathcal V s_i$ is proportional to $(\mathcal V^{4/3}v_i)^{3/4}$, nondecreasing without division by zero. This is one entropy assignment. The energy equations alone do not establish thermal equilibrium or microscopic reversibility.

For the scaled rule, freeze $n$ and consider the local exchange terms only. The reversible motion is canonical in $(\phi,u)$ at fixed $A,d,r$ with Hamiltonian $e$. Equivalently $\{\phi,u\}=1$, $\{X,u\}=-g_\phi$ and all other independent brackets vanish by the coordinate change. Both bath entropies commute with $e$. With $j=0$ and both temperatures positive, let $w_1=(-1,X,0,0)^T$, $w_2=(0,0,-1,u/M^2)^T$ in coordinates $(X,d,u,r)$. The dissipative rates equal
$$
\left[\frac{\lambda T_D}{M^2}w_1 w_1^T+\gamma T_\rho w_2 w_2^T\right]\nabla(s_D+s_\rho).
$$
Both vectors are orthogonal to $\nabla e$. The matrix is positive semidefinite and exchanges energy internally. This gives a local mechanical and dissipative representation. A Poisson bracket for the full fluid, gravity, fluctuations and a microscopic implementation of the trigger remain open.

## What if the baths exchange heat?

In a robustness test add $-L$ to $\dot D$ and $+L$ to $\dot\rho$, with
$$
L=k[D-\zeta(D+\rho)],\qquad
\zeta=\frac{\alpha_D}{\alpha_D+\alpha_\rho},\quad 0\le k\le0.19 .
$$
Update $\dot d,\dot r,\dot A$ consistently. Both densities remain nonnegative at either empty boundary. The added entropy production $L(1/T_\rho-1/T_D)$ is nonnegative at positive temperatures since $L$ has the sign of $T_D^4-T_\rho^4$.

**For either rule, no donor angle triggers during loading, and onset occurs within 0.0094 model time units after cutoff.** Until onset the field remains at zero and the two baths affect the dynamics only through their sum. Extend this inactive solution provisionally. By [the loading bound](WRITE.md) at cap 220 and [the launch bounds](../coherent/ANGLES.md), $T<0.00882$, $0.012951<e_0<0.013035$ at cutoff and $D+\rho<0.0045e_0$ there. During contraction both $a^4 e$ and $a^4(D+\rho)$ are nondecreasing during loading. Integrating the $D$ equation therefore gives
$$
d\le D\le (2\lambda+0.19\cdot0.0045) T e_0 < 2.4\times10^{-6}
$$
through cutoff.

After cutoff set $t=0$ there. Until onset, $X^2/2$ decays as $\exp(-2\lambda t)$. The shell stays contracting through $t=0.0094$ if still inactive by the [initial box bounds](../coherent/TURN.md), which use only nonnegative energy and the pressure bounds at this stage. For the respective trigger variable $z=D$ or $d$, while $z\le z_*=2.4\times10^{-6}$,
$$
\dot z\ge 2\lambda(0.9955)e_0(4.699/4.7)^4(1-2\lambda t)-0.19 z_* .
$$
The lower bound at $t=0.0094$ times that duration exceeds $z_*$. This proves onset. [The trigger proof](TRIGGER.md) extends the comparison through transfer for this range of exchange rates. [Symbolic and rational tests](check_thermo.py) cover the identities and constants above.
