# How a collapsing dust shell transmits scalar gravitational waves

The pressureless donor can be kept as a moving interface for each scalar harmonic of degree $\ell\ge2$. **Five ordinary differential equations** close the matching at the donor given the two incident characteristic derivatives. They account for the displacement and momentum of the dust. No time derivative of the incident data appears in the evolution. The [first reflection calculation](SYMBOL.md) uses this map.

Use the [dust continuation](../../checkpoint_2026_12_14/tensor/JUNCTION.md) only **after emission**. The layer has no tension, pressure, anisotropic stress or continuing source, and the bulk on each side is vacuum with cosmological constant $-6$. These assumptions differ from the receiver's material law. The equations do not establish that the emitter must become dust or determine its perturbations at cutoff.

## Two orientations and clocks

Let $R(\tau)$ be the donor radius, with a dot denoting its proper time derivative, $H=\dot R/R$, $m$ the conserved mass parameter and $\rho=m/R^3$ the surface density in the receiver's tension units. Use $i$ for the pure anti-de Sitter interior and $o$ for the exterior annulus. Write
$$
 [X]=X_o-X_i,\qquad \langle X\rangle=(X_o+X_i)/2,\qquad
 f_j(r)=1+r^2-\mu_j/r^2,\qquad (\mu_i,\mu_o)=(0,\mu).
$$
Choose the normal $n_j$ toward **increasing radius on both sides**. Use static coordinates $(T_j,r)$ wherever $f_j>0$. With $d=2\rho$, the two background logarithmic curvatures are
$$
 \begin{aligned}
 \beta_i&=\mu/(4mR)+\rho,\qquad \beta_o=\mu/(4mR)-\rho,\\
 \alpha_i&=-d,\qquad\alpha_o=d,\\
 u_j&=(R\beta_j/f_j,\dot R),\qquad n_j=(\dot R/f_j,R\beta_j).
 \end{aligned}
$$
Thus $\beta_j=n_j(r)/R$ includes a divisor $R$ absent from the square root in the [trajectory calculation](../../checkpoint_2026_12_14/tensor/PATHS.md). The extrinsic curvature has entries $\alpha_j,\beta_j,\beta_j,\beta_j$ using $K_{ab}=e_a^A e_b^B\nabla_A n_B$. The jump law is $[K^a{}_b]=-6S^a{}_b+2\,{\rm tr}(S)\delta^a_b$ for stress in tension units.

Suppress a side label on formulas that hold separately. With $x=\mu_j/R^2$ and primes denoting radial derivatives of static functions, the identities used below are
$$
 \beta^2-H^2=f/R^2,\qquad
 \dot\beta=H(\alpha-\beta),\qquad
 \dot H=(1-2x)/R^2+\beta(\alpha-\beta).
$$
Extend the normals by orthogonal geodesics for the matching calculation. Then $\beta_{,n}=f'/(2R)-\beta^2$ and $\alpha_{,n}=f''/2-\alpha^2$. These follow from the orbit Hessian $\nabla_a\nabla_b r=f' g_{ab}/2$ and the orbit sectional curvature $-f''/2$. In particular
$$
 [\beta]=-d,\quad [\alpha]=2d,\quad
 [\beta_{,n}]=2\mu/R^4,\quad [\alpha_{,n}]=-3\mu/R^4 .
$$

## Matching the embeddings

Use [bulk longitudinal gauge](../scalar/JUNCTION.md) separately on the two sides. Suppress the harmonic with eigenvalue $k^2=\ell(\ell+2)$ and write $K=k^2/R^2$ for its physical eigenvalue. In proper and normal coordinates at the donor use metric variations $\delta g_{\tau\tau}=-2A_b$, $\delta g_{\tau n}=B$, $\delta g_{nn}=2C$, $\delta g_{ij}=-2R^2\psi\,\gamma_{ij}$, with $\gamma$ the metric on the unit three-sphere. Here $b$ on $A_b$ denotes the bulk. The angular trace-free induced metric equates the two tangential scalar displacements along the sphere. The time-angular component then equates the tangential time displacements. Set these common tangential displacements to zero by intrinsic coordinates. Keep separate normal displacements $\zeta_j$.

The angular trace-free curvature jump is proportional to $-[\zeta]$ times the trace-free angular Hessian. It must vanish for dust. Its Hessian has nonzero norm at these degrees, so the two normal displacements agree. Denote them by $\zeta$. Continuity of the lapse and spatial metric demands
$$
 A=A_b+\alpha\zeta,\qquad \Psi=\psi-\beta\zeta
 \quad\text{on either side}.
$$
Using the background jumps, these are equivalent to
$$
 \boxed{\zeta=-[\psi]/d,\qquad [A_b-2\psi]=0.}                     \tag{1}
$$
A common displacement survives. Setting it to zero by analogy with the reflected receiver would overconstrain the problem.

For the dust write $\delta S^\tau{}_\tau=-\delta\rho$ and $\delta S^\tau{}_i=J\,\widehat D_i\mathbb S$, where $\mathbb S$ is the suppressed harmonic and $\widehat D$ is the unit sphere derivative. The other Israel rows are
$$
 [M]=-6J,\qquad [S_*]=-2\delta\rho,\qquad [T_*]=4\delta\rho,            \tag{2}
$$
where
$$
 \begin{aligned}
 M&=B/2,\\
 S_*&=S_0+\beta_{,n}\zeta+H\dot\zeta+K\zeta/3,
 & S_0&=-\psi_{,n}-\beta C+HB,\\
 T_*&=T_0+\alpha_{,n}\zeta+\ddot\zeta,
 & T_0&=A_{b,n}-\alpha C+\dot B.
 \end{aligned}
$$
$S_*$ is one third of the spatial trace. The common term $\dot\zeta-H\zeta$ in the time-angular curvature cancels in its jump. These are the [displaced-surface equations](../scalar/JUNCTION.md) with the present orientation and the full two-sided jump coefficient.

## Reducing normal derivatives

Use the [scalar master reconstruction](../scalar/MASTER.md) with the appropriate mass on each side. Denote the Kodama–Ishibashi master wave by $\Phi$ and set
$$
 \begin{gathered}
 q=k^2-3+6x,\quad g=R^{3/2}q,\quad L=1/(2Rq),\quad
 h=12x/q,\quad G=3/2-h,\quad D=q/(3R^2)-f'/(2R),\\
 Y=(g\Phi)|_R,\quad w=\dot Y,\quad z=n(g\Phi)|_R,\qquad
 y=LY,\quad r=Lw,\quad s=Lz .
 \end{gathered}
$$
Here $g$ extends as a radial function before the normal derivative. In the remaining interface formulas $r$ is a scaled derivative, distinct from the bulk radial coordinate. The auxiliary $h$ here is dimensionless and is unrelated to enthalpy. Put
$$
 \psi=Hr-Dy-\beta s,\qquad
 {\cal A}=Hr-\left[(1-h)D+\frac q{3R^2}\right]y+
                      [\alpha-(2-h)\beta]s .                        \tag{3}
$$
Then
$$
 A_b={\cal A}-\dot r,\qquad M=L(\dot z-\alpha w),\qquad
 S_0=\frac{z-\beta Y}{6R^3}+H M .                                  \tag{4}
$$
For example the coefficient called $U$ in the master reconstruction equals $2[(G-1)D+q/(3R^2)]$. The $A_b$ formula follows by adding $\dot r=L\dot w+(h-1)Hr$ to the reconstructed lapse. The spatial curvature follows by taking the normal derivative of the angular potential before restricting to the shell. All second time derivatives cancel there. Equations (2) and (4) give the dust density in the zero-shift coordinates,
$$
 \boxed{\delta\rho=3HJ-\frac{[z-\beta Y]}{12R^3}
                         -\frac{\mu}{R^4}\zeta .}                     \tag{5}
$$
The last term comes from moving both boundaries. It depends on the jump in the normal gradient of the background angular curvature.

## Why dust conservation closes the last equation

On either side the normal-angular vacuum equation and $C=\psi-A_b$ give
$$
 T_0+2S_0=(\beta-\alpha)A_b+\dot M+3HM .
$$
Take the jump and use $A_b=A-\alpha\zeta$. The bending coefficient vanishes because
$$
 [\alpha_{,n}+2\beta_{,n}+\alpha(\alpha-\beta)]=0 .
$$
It follows that $[T_*+2S_*]=-6(\dot J+3HJ+\rho A)$. Thus the temporal jump in (2) is precisely the dust momentum equation once the other conditions hold.

The density in (5) automatically satisfies the remaining conservation equation. To see this define $P_0=\dot\Psi+H A$, $W_0=\dot\zeta-H\zeta$. Differentiate (3) and use (4) and the background relations. On either side one obtains
$$
 P_0=\frac{HY-w}{6R^3}-\beta M-\beta W_0,\qquad
 \frac{d}{d\tau}(z-\beta Y)=2RqM+(\alpha-\beta)(w-HY).
$$
With $\Delta=\delta\rho-3HJ$, these imply
$$
 \dot\Delta+3H\Delta=3\rho P_0+(K-3\dot H)J.
$$
The $W_0$ terms cancel by $[\beta(\alpha-\beta)]=2\mu/R^4$. Substitution of the momentum equation gives $\dot{\delta\rho}+3H\delta\rho=3\rho\dot\Psi+KJ$. There is no extra density datum once compatible wave and bending data are fixed. Conversely, prescribing independent dust data constrains the initial wave traces.

## Five equations with two characteristic inputs

Label outgoing and ingoing rays by $U_j=T_j-x_{*j}$ and $V_j=T_j+x_{*j}$ with $dx_{*j}/dr=1/f_j$. On each side
$$
 \dot U=\frac1{R(\beta+H)},\qquad \dot V=\frac1{R(\beta-H)},
 \qquad nU=-\dot U,\quad nV=\dot V .
$$
Inputs arrive from the annulus on the outside and from smaller radii on the inside. Normalize them and the outputs by
$$
 \begin{aligned}
 I_o&=\sqrt R\,\dot V_o\partial_{V_o}\Phi_o,&
 I_i&=\sqrt R\,\dot U_i\partial_{U_i}\Phi_i,\\
 O_o&=\sqrt R\,\dot U_o\partial_{U_o}\Phi_o,&
 O_i&=\sqrt R\,\dot V_i\partial_{V_i}\Phi_i .
 \end{aligned}
$$
Each partial derivative holds the other null coordinate fixed. In particular no ratio of the two different static times enters the interface map.

Choose the five state variables
$$
 y_o,\quad y_i,\quad a=[r],\quad b=[s],\quad j=J-\rho p,\qquad
 p=\langle r\rangle .
$$
Here $a,b,p$ denote auxiliary quantities, not the radius, a field coupling or a pressure. A common intrinsic time shift by $-p$ changes the momentum to $j$ and the lapse to $\langle{\cal A}\rangle$, because $\langle\alpha\rangle=0$. If needed, the density in those shifted coordinates is given by (5) with $j$ in place of $J$. The combinations $\Delta$ and $\zeta$ are unchanged by this intrinsic time shift.

Since $Lg=\sqrt R/2$, addition and subtraction of proper and normal derivatives give
$$
 C_o^*=r_o+s_o=I_o+G_o(H+\beta_o)y_o,\qquad
 C_i^*=r_i-s_i=I_i+G_i(H-\beta_i)y_i .
$$
Solve algebraically at every stage,
$$
 p=(C_o^*+C_i^*-b)/2,\qquad
 r_o=p+a/2,\quad r_i=p-a/2,\quad s_o=C_o^*-r_o,\quad s_i=r_i-C_i^*.
$$
The complete evolution is
$$
 \boxed{\begin{aligned}
 \dot y_j&=r_j+(h_j-1)H y_j,\qquad j=o,i,\\
 \dot a&=-Ha+\left[(-1-x/R^2+hD)y+(\alpha+h\beta)s\right],\\
 \dot b&=-Hb+H[h s]-2\rho p-6j,\\
 \dot j&=-3Hj-\rho\langle{\cal A}\rangle .
 \end{aligned}}                                                    \tag{6}
$$
The subscript $j$ in the first line labels a side. The unsubscripted $j$ in the last two lines is the shifted momentum. To derive the second line use $\dot a=[{\cal A}-2\psi]$ from (1). For the third, $\dot s=(h-1)Hs+\alpha r+M$ and $[\alpha r]=4\rho p$. The last equation follows by differentiating $J-\rho p$ with $\dot\rho=-3H\rho$. Finally return
$$
 \boxed{O_o=I_i+a-b-[G(H-\beta)y],\qquad
        O_i=I_o-a-b+[G(H+\beta)y].}                                \tag{7}
$$
The derivative $\dot\Phi_j$ computed from $2y_j/\sqrt R$ agrees with $(I_j+O_j)/\sqrt R$. Thus compatible wave traces stay compatible. Neither the raw master field nor its normal derivative was assumed continuous at the dust layer.

For a fixed degree and smooth timelike trajectory in a compact portion of the static regions with $R>0$ and $m>0$, the coefficients of (6) are bounded. A linear initial value problem determines a unique interface response to supplied continuous inputs. Use enough differentiability for the metric reconstruction and classical jumps, or use the equations piecewise with consistent one-sided data. Zero state and zero inputs produce zero outputs. There is immediate transmission of the opposite input in (7), while reflection from an initially quiet layer first involves a time integral. This statement concerns the interface. The incident data themselves depend on propagation in both vacuum regions.

The [symbolic checks](check_donor.py) test the background, reconstruction, normal-angular identity, conservation, shifted equations, characteristic map and first reflection coefficient, including deliberate sign and omission controls. This construction alone gives no estimate uniform in degree and no global stability or post-horizon statement.
