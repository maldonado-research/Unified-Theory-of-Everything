# An independent calculation with the axial master field

The [wave-gauge calculation](FRONT.md) has a useful check. In the odd quadrupole sector the linearized Einstein–Vlasov equations admit a first-order system whose couplings have **no derivatives** of the evolving fields. This makes it possible to follow the first outgoing signal through matter, including the response of the particles. The [vacuum continuation](VACUUM.md) uses the same master field.

## Geometry and normalization

Use $8\pi G=c=1$, signature $(-+++)$, $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots$ and optical radius $z$ with
$$
 ds^2=N^2(-dt^2+dz^2)+r^2d\Omega^2,\qquad
 r'=N\sqrt{1-2m/r}.
$$
Primes denote $\partial_z$ at fixed $t$. Indices $A$ run over $t,z$ and $a,b$ over the unit sphere. Use the [earlier quadrupole](../../checkpoint_2026_12_30/phase/AXIAL.md) with $X_\phi=\sin^2\theta\cos\theta$, $X_\theta=0$, $X_{ab}=\nabla_{(a}X_{b)}$, $\nabla^a X_{ab}=-\lambda X_b/2$ and $\lambda=(\ell-1)(\ell+2)=4$. All perturbations are derivatives at $\varepsilon=0$.

An odd angular displacement $\xi^a=\alpha(t,z)X^a$ adds $r^2\partial_A\alpha\, X_a$ and $2r^2\alpha X_{ab}$ to the mixed and angular metric perturbations. Set the latter to zero, which uniquely fixes the odd gauge. In this Regge–Wheeler gauge write
$$
 \delta g_{Aa}=h_A X_a,\qquad
 \delta T_{Aa}=(L_A+P_t h_A)X_a,\qquad \delta T_{ab}=U X_{ab}.
$$
Here $P_t$ is one tangential pressure. The reconstructed $h_A$, currents $L_A$ and shear $U$ are the Gerlach–Sengupta invariants $k_A,L_A,2L$ in [Gundlach and Martín-García, Eqs. (12)–(13), (18)–(20)](https://arxiv.org/pdf/gr-qc/9906068v1). Their perfect-fluid specialization $L=0$ would omit the source of interest.

Define $A_A=h_A/r^2$ and
$$
 Z=\frac{r^4}{N^2}(\partial_t A_z-A_t'),\qquad \psi=Z/r .
$$
This is $Z=r^4\Pi$ with orbit volume form $\epsilon_{tz}=N^2$. In these conventions the three odd Einstein equations are
$$
 Z'+\lambda h_t=2r^2L_t,\qquad
 \partial_t Z+\lambda h_z=2r^2L_z,\qquad
 \partial_t h_t-h_z'=-N^2 U . \tag{1}
$$
For example $\delta G_{t a}-P_t h_t X_a$ equals $\delta R_{t a}-R^\phi{}_\phi h_t X_a=(Z'+\lambda h_t)X_a/(2r^2)$. The [tensor calculation](check_axial.py) also checks the other components directly. Compare Eqs. (62), (68)–(69), (73) of the same reference.

Angular stress conservation gives
$$
 \partial_t(r^2L_t)-(r^2 L_z)'=-\tfrac12\lambda N^2 U .
$$
For this axisymmetric harmonic it follows immediately by writing the $\phi$ equation as $\partial_\mu(\sqrt{-g}\,T^\mu{}_\phi)=0$. Consequently the time derivative of the residual of the first equation in (1) vanishes by the last two. The first is the constraint. Eliminating $h_A$ from the definition of $Z$ gives
$$
 (\partial_t^2-\partial_z^2+V)\psi=2r(\partial_t L_z-L_t'),\qquad
 V=\lambda N^2/r^2+2(r'/r)^2-r''/r
 =N^2\left[\frac{6}{r^2}-\frac{6m}{r^3}+\frac{\rho-P_r}{2}\right].
$$
The final equality uses the static Einstein equations and $\ell=2$. A regular cutoff with vanishing currents at the surface gives continuous $Z$ and $Z'$ by (1) and continuity of $h_A$. This agrees with the [junction equations (26)–(31)](https://arxiv.org/pdf/gr-qc/0012056v1).

## Removing derivatives from the matter coupling

Use canonical spatial momenta $(P_z,P_a)$, $J=\Omega^{ab}P_aP_b$ for unit sphere metric $\Omega$, $W^2=1+P_z^2/N^2+J/r^2$, $E=NW$, $v=P_z/(NW)$ and $B=X^aP_a$. Let $D=\{\,\cdot\,,E\}$ be the static Hamiltonian flow, so $Dz=v$. At fixed canonical momentum the Hamiltonian perturbation is $-(A_t+v A_z)B$. For the equilibrium $f(E,J)$ and its canonical variation $f_1$, use
$$
 g=f_1+f_{P_z} A_z B .
$$
This is the variation holding the shifted radial momentum $P_z-A_z B$ fixed. In the orthogonal frame with this shift, $d^3p=dP_z\,dP_\theta\,dP_\phi/(Nr^2\sin\theta)$ to first order. The pressure terms in the original variables are absorbed in
$$
 L_t X_a=-N\!\int gP_a\,d^3p,\quad
 L_z X_a=\int g\frac{P_zP_a}{W}\,d^3p,\quad
 U X_{ab}=\int g\frac{P_aP_b}{W}\,d^3p . \tag{2}
$$
For example replacing $P_z$ in the radial stress numerator by the shifted momentum plus $A_z B$ produces exactly $P_t h_z X_a$, which is subtracted in $L_z$. The shift vector gives the corresponding $P_t h_t X_a$ in the time component.

The linearized Vlasov equation is $(\partial_t+D) f_1=\{f,(A_t+v A_z)B\}$. Differentiating $\{f,E\}=0$ in $P_z$ gives $D f_{P_z}=-\{f,v\}$. Substitution now gives
$$
 (\partial_t+D)g=f_{P_z}B\,\frac{N^2Z}{r^4}
       +\{f,B\}(A_t+vA_z)+f_{P_z}A_z\,DB . \tag{3}
$$
Only first derivatives of $f$ appear. For $C^1$ equilibria the differentiations are valid distributionally, or along the static characteristics using $f_{P_z}=f_E v$ and conservation of $E,J$. The first moments of transport imply stress conservation by integration in momentum. Angular rotations and parity commute with the linear system, so (2) stays in the original odd quadrupole even though $g$ can acquire further momentum dependence.

Write $R=(h_t-h_z)/r$, $S=(h_t+h_z)/r$. The definition of $Z$ and (1) give
$$
 \begin{aligned}
 (\partial_t+\partial_z)R&=-N^2(U+Z/r^2)/r+(r'/r)S,\\
 (\partial_t-\partial_z)S&=-N^2(U-Z/r^2)/r-(r'/r)R,\\
 \partial_t Z&=2r^2L_z-\lambda h_z .
 \end{aligned} \tag{4}
$$
Equations (2)–(4) are closed. On a finite strip about the first outgoing ray, assume the background is regular, $N,r$ stay positive, the particles have compact momentum support with $|v|\le v_m<1$, and $f$ is $C^1$. These hypotheses apply on the ray from an interior positive radius of the [finite sphere](../../checkpoint_2026_12_30/phase/SPHERE.md) to a fixed vacuum receiver. The couplings are bounded on continuous functions there. Integrating along the four families of characteristics gives a unique continuous solution by iteration on short time intervals, with zero perturbation ahead of the front. The strip only depends on itself and initial data, since the delay defined below is nondecreasing on every forward characteristic. No center condition is sampled.

## Which term arrives first?

Use unchanged initial spatial geometry and extrinsic curvature. In the fixed gauge $h_t,h_z,Z$ vanish initially. Let $p\ge2$, $b$ smooth on the available velocities, and $\chi$ equal $(z_*-z)_+^p$ near the outer edge $z_*$ of its support. The prepared distribution has derivative
$$
 g_{\rm in}=\chi(z)(1-v)b(v) f\,
       X_{\hat a\hat b}p^{\hat a}p^{\hat b}/W^2 .
$$
Hats here use orthonormal axes on the unit sphere for $X$ and physical tangential momentum components for $p^{\hat a}$. The tangent direction average sets both currents to zero, satisfying the constraint. The angular fourth direction average has coefficient $1/8$ for each of three pairings, two surviving contraction with $X$. Therefore
$$
 U_{\rm in}=\frac{r^2\chi}{4}\int(1-v)b(v)\,d\mu_z,\qquad
 \int a(v)\,d\mu_z=\int a(v) f\, p_\perp^4\,d^3p/W^3 .
$$
For $b(v)=v^{2j-1}(1+v)$, $j\ge1$, even $U_{\rm in}$ vanishes by radial reversal. All initial stress-energy components then match the unperturbed ones.

We estimate the **time derivative** directly. The differentiated system is (2)–(4) with initial data
$$
 \dot R_{\rm in}=\dot S_{\rm in}=-N^2U_{\rm in}/r,\quad
 \dot Z_{\rm in}=0,\qquad \dot g_{\rm in}=-Dg_{\rm in}.
$$
Indeed the coefficients are time independent. Integrating the solution for these derivatives in time and adding the initial data recovers the original characteristic equations by uniqueness. This requires the first flow derivatives of the initial data, with no second derivative of the equilibrium at the energy cutoff.

Let $d=t+z_*-z$ be the delay. Fix a finite observation time bound and $0\le d\le\delta$ small. The freely transported $\dot g_{\rm in}$ has size $O(\delta^{p-1})$ and is confined to $t\le\delta/(1-v_m)$ since the delay grows at rate $1-v$. Thus on any characteristic its time integral is $O(\delta^p)$. In the differentiated (4) this estimate applies also to its moments. All initial metric derivatives are $O(\delta^p)$. Bounded couplings and Grönwall therefore give $O(\delta^p)$ for the three metric derivatives and the forced part of $\dot g$. A particle characteristic spends at most $\delta/(1-v_m)$ in the strip, improving the latter to $O(\delta^{p+1})$.

The incoming $\dot S$ and stationary $\dot Z$ have size $O(\delta^p)$ during launch. For $t>(1+1/(1-v_m))\delta$, both have size $O(\delta^{p+1})$ since their backward paths leave the strip within $\delta$ and miss the free particle term and initial data. Hence their integrated effect in the outgoing equation is $O(\delta^{p+1})$.

Along $z=z_*+\tau-d$ take $\delta=d$. Transport back to $t=0$ over $\tau=O(d)$ gives initial depth $d-(1-v)\tau+O(d^2)$, with all smooth momentum and frame factors changed by $O(d)$. In $-Dg_{\rm in}$ only the derivative of $\chi$ contributes through order $d^{p-1}$. Free transport therefore gives
$$
 \dot U_{\rm free}=
 \frac{r_*^2}{4}\int p v[d-(1-v)\tau]_+^{p-1}(1-v)b(v)\,d\mu_*
 +O(d^p)
$$
during launch. Compact momenta and $p\ge2$ make the remainder uniform. Here stars denote evaluation at $z_*$. Integration of $p[d-(1-v)\tau]_+^{p-1}$ over $\tau\ge0$ gives $d^p/(1-v)$. The transported initial $\dot R$ supplies the complementary weight $(1-v)b(v)$. Thus at a fixed exterior station
$$
 \dot R=-\frac{r_*N_*^2}{4}d^p
     \int\big[(1-v)b(v)+v b(v)\big]\,d\mu_*+O(d^{p+1}).
$$

In vacuum the trace-free angular tidal perturbation in an orthonormal static frame is $\mathcal E X_{\hat a\hat b}$ with
$$
 \mathcal E=\frac{\partial_t h_t-(N'/N)h_z}{N^2 r^2}
 =-\frac{N_*^2}{N^2}\frac{r_*}{8r}\,d^p\int b(v)\,d\mu_*+O(d^{p+1}).
$$
The first equality follows from $\delta R_{t a t b}$ in the fixed gauge. Frame corrections mixing angular and orbit directions multiply vanishing background curvature components, and the background angular tide is isotropic. The second uses $h_z=O(d^{p+1})$ obtained by integrating its time derivative at the receiver. For the probes above only the even part $v^{2j}$ of $b$ contributes, as used in the [recovery calculation](INVERSE.md). The result concerns linear response for small positive delay. It does not give a bound on the later waveform or nonlinear stability.
