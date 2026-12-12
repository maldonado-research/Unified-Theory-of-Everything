# Measuring the small timing effect without subtracting almost equal numbers

Two things happen at once when an echo arrives. A wave removes energy from the surface and increases the bulk mass. To leading order these changes cancel in the gravitational constraint. This is why a finite change in the mass parameter can coexist with an extremely small change in the time of maximum radius.

Use [the exact return estimates](RETURN.md). Compare histories sharing the same state when $\eta=5$. Define $t=\eta-5$, $T=\alpha_5$ and $v_*(t)=\tan(T-t)$. We use $p$ for the rescaled endpoint variable. The reference transport equation on $0\le t\le T$ is

$$
p_*'=\widehat h+\widehat j-\tfrac32 v_*p_*,\qquad p_*(0)=0.
$$

Here $\widehat h(t)=\pm R(t)$ and $\widehat j$ is an admissible incoming bulk history in conformal units. The response to the pair is

$$
D(t)=\tfrac94 v_*p_*^2-3p_*\widehat j,\qquad
I=\int_0^T D(t)\,dt,\qquad I_G=\int_0^T 2v_*D(t)\,dt .
$$

For a source with its own dynamics, use the actual input up to the endpoint. A continuation over a missing end interval must respect the same integrated bounds. Zero extension is sufficient. This formula does not calculate the source's response from a bulk action.

## Relation to the exact expansion

Let $\eta_{\rm turn}$ be the first zero of $H$ after 5, and $a_{\rm turn}$ the radius there. Then, under the hypotheses of the return proof,

$$
\begin{aligned}
G_5(\eta_{\rm turn}-5-T)
&=-\tfrac12\left(\tan T+\tfrac13\tan^3T\right)+I+\mathcal E_1,\\
a_{\rm turn}^2-G_5
&= -\tfrac14\left(\sec^4T-1\right)+I_G+\mathcal E_2,
\qquad |\mathcal E_i|<10^{-55}.
\end{aligned}
$$

The first term of each expression is present even with no echo. Subtracting that no-echo comparison removes it. The radius formula uses $G=a^2$ at $H=0$. The errors refer to exact data and exact integration of the response functional. **They are not uncertainties on the numerical examples.**

To check the approximation, write $v=aH$. The exact constraint gives $a^2e=(1+v^2-\mu/a^2)/(2+e)$. Therefore the $-2a^4e^2$ term in $\Delta$ must be retained. Its difference from $-(1+v^2)^2/2$ is bounded by $500/A^2$ on the interval, where $A=a_5$. The scalar energy integral and the bounds on $q=a^{3/2}\beta$ from the return proof, together with $\int a^4(j^2+h^2)d\eta\le8/A$, give

$$
\int\left|\Delta+\tfrac12(1+v^2)^2-\tfrac94vp^2+3p\widehat j\right|d\eta
<3\times10^{-63}.
$$

On the common interval $|v-v_*|<8\times10^{-125}$ by the angle bound and $\sec^2(1.2)<10$. Damping the difference of the transport equations gives $|p-p_*|<2\times10^{-89}$ using the initial bound on $p_5$. Also $|G_5/G-1|<4800/10^{128}$. Thus these substitutions contribute less than $10^{-80}$ to each scaled integral, using $\int|\widehat j|dt\le4$ and the earlier energy bounds. The end intervals differ by less than $8\times10^{-126}$. The only potentially unbounded term of the reduced integrand is linear in $\widehat j$. Cauchy–Schwarz bounds its integrated size there by $18\sqrt{8\cdot8\times10^{-126}}$, with an additional factor at most 6 for $I_G$. These estimates suffice for the stated remainder. Integrating the surviving geometric term directly gives the two trigonometric expressions.

## A closed phase test

For the instantaneous test law $\widehat j=\lambda\widehat h$, $|\lambda|\le1$, let $P_0$ solve reference transport with $\widehat j=0$. Then $p_*=(1+\lambda)P_0$. Put

$$
U=\tfrac94\int_0^T v_*P_0^2\,dt,\qquad V=\tfrac32 P_0(T)^2 .
$$

Since $P_0\widehat h=(P_0^2)'/2+\tfrac32 v_*P_0^2$,

$$
I=(1+\lambda)[U-(U+V)\lambda] .
$$

The coefficient changes sign at $\lambda=U/(U+V)$ when $U+V>0$ and $V>0$. This is a change in the **direction of a timing correction**, with contraction in every case. Equal in-phase return gives $-3P_0(T)^2$. An opposite sign of equal size cancels this leading contribution. For the same in-phase test, integration by parts gives $I_G=-6\int_0^T\sec^2(T-t)P_0^2dt$, strictly negative for a nonzero signal of positive duration. Flipping both wave signs together leaves the leading responses invariant. Flux pressure still appears in the exact equations when $j^2=h^2$.

## Numerical test with a delay

The other tests use $\widehat j(t)=\lambda\widehat h(t-\delta)$, zero for $t<\delta$. Here $\delta$ is a chosen conformal delay. The two signs at a given delay have equal power histories. Their interference with the stored endpoint displacement differs. A bulk with $\mu_5>9$ and these choices cannot deplete its mass before the turn since $W_j\le W_h\le1$ and the mass coefficients are bounded close to unity. These are tests of the junction, not trajectories derived for a particular donor. In the [deep-source example](GRAVITY.md) only the first row can occur before contraction.

| Bulk amplitude gain | Delay | Center $I$ | Offset $I$ |
| ---: | ---: | ---: | ---: |
| 0 | 0 | +3.5630 × 10⁻⁶ | +1.2863 × 10⁻⁶ |
| +1 | 0 | −4.8301 × 10⁻⁹ | −6.6508 × 10⁻⁷ |
| −1 | 0 | 0 | 0 |
| +1 | 0.02 | −1.3234 × 10⁻⁵ | −5.0951 × 10⁻⁶ |
| −1 | 0.02 | +1.3414 × 10⁻⁵ | +4.3492 × 10⁻⁶ |
| +1 | 0.4 | −1.7852 × 10⁻⁶ | −4.7004 × 10⁻⁶ |
| −1 | 0.4 | +4.7104 × 10⁻⁶ | +3.0512 × 10⁻⁶ |

The coefficients use $T\simeq\eta_0+\alpha_0-5$ estimated from the two prior numerical snapshots. They are **scaled** by the enormous squared length $G_5$. In particular $2R_0\le G_5\le(2+s_0)(1+3\epsilon_0)R_0+\mu_5$ by the pre-echo estimates for $a^4r$ and $a^4(e+L+d^2)$. Using $G_5\simeq2R_0$ gives example delays of order $2.1\times10^{-135}$ and $5.9\times10^{-136}$ in conformal units when there is no immediate reply. Direct subtraction of floating-point turnaround times cannot measure these differences. The numerical scale estimates are model diagnostics. There is no proposed physical timing measurement.

[Response code](response.py) · [Numerical record](RESPONSE.json) · [Independent early-history and endpoint checks](check_independent.py)
