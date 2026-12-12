# An independent test of the propagation front

A smooth pressure pulse of compact support can test causality without specifying a possibly incompatible initial velocity at a wave endpoint. We give an exactly solvable example of the [material action](../material/CURRENT.md) with its [heat line](../material/HEAT.md). The material kinetic coefficient is positive. Yet a density perturbation has no finite propagation speed. This result applies to the ideal continuum with unrestricted spatial frequencies.

## A preparation with constant reduced coefficients

Use a prescribed flat wall with infinite spatial extent, proper time $t$, material density $n=1$ and material at rest. Set $g=0$. The incident lead is quiet and constant. Take two internal half-lines, with no incoming waves. Put the scalar at a static minimum $\phi_v$ with $V'(\phi_v)=0$ and let the first line be a constant $w=Y_0$ throughout its length. This offset carries zero free-wave energy but affects the interaction. Prepare the heat line for $t\ge0$ with

$$
w_h(t,\xi)=F(t-\xi),\qquad
F\text{ smooth, with compact support in }(-\infty,0).
$$

Choose $F$ nonzero. Its pulse moves away from the wall endpoint, where $M=-\sqrt n\,w_h(t,0)=0$. The integrated heat density is constant, $r=\int_{\mathbb R}F'(z)^2\,dz>0$. The first line carries no background radiation. Neither endpoint exerts a background force or pressure. This is a solution on the fixed metric. A constant material pressure needs no gradient to support it. The full wave profile translates, while the local coefficients used below are constant.

These data are different from the prepared cosmological launches. They allow constant offsets on the first line and an initially populated outgoing heat line. The result concerns the matter model, with no use of a gravitational constraint.

## A closed linear subsystem

Let $\chi=\delta n/n$ and $\mathbf v$ be the physical velocity perturbation. To first order the expansion is $\theta=\nabla\cdot\mathbf v=-\dot\chi$. Set $\varphi=\delta\phi$ and define the background constants

$$
\beta=B(\phi_v),\quad d=\beta+Y_0,\quad C=\beta+Y_0/2,
\quad b=B'(\phi_v),\quad m^2=V''(\phi_v).
$$

The free line equations can be treated exactly even for changing local density. Per unit material number along a material worldline with proper time $\tau$, the line action has kinetic weight $n^{-1/3}$ and gradient weight $n^{1/3}$. Changing to $d\lambda=n^{1/3}d\tau$ gives the unit wave action. Thus an outgoing wave remains outgoing until a return is supplied. Its integrated energy per physical volume is $n^{4/3}$ times the wave energy in $\lambda$. The two endpoint powers start at second order about this preparation. From undisturbed initial fields we obtain $\delta r=4r\chi/3$.

The linear endpoint equations have no incoming signal. In particular the two boundary relations on the first line give

$$
\delta A_x=\delta\dot w_0+b\dot\varphi+C\theta,\qquad
-\delta\dot w_0=-\delta\dot A+b\dot\varphi+C\theta .
$$

Here $x$ in $A_x$ points into the incident half-line. Hence $\delta A_x=\delta\dot A$ and the initially quiet lead remains quiet. The outgoing endpoint derivative is $\delta\dot w_0=-b\dot\varphi-C\theta$. These relations also follow directly by varying the current action at the uniform state. The heat endpoint contributes $-\dot\varphi$ to the scalar force. Its pressure $M\dot\phi/2$ starts at second order.

The first interaction contributes pressure $-C^2\theta-b\beta\dot\varphi$ and force $-b^2\dot\varphi-bd\theta$. The scalar stress has zero first variation at this minimum. There is no first-order momentum flux from the quiet lead. With a test force density $\nabla f$ on the material, conservation of momentum and the scalar equation give

$$
\begin{aligned}
\mathcal K\dot{\mathbf v}+\nabla\left(\mathcal B\chi+C^2\dot\chi-b\beta\dot\varphi\right)&=\nabla f,
&\mathcal K&=\tfrac43r,\qquad \mathcal B=\tfrac49r,\\
\ddot\varphi-\nabla^2\varphi+(1+b^2)\dot\varphi+m^2\varphi&=bd\dot\chi .
\end{aligned}
$$

Use retarded data with all perturbations initially zero and $f$ supported strictly after $t=0$. Both the material and endpoint perturbations then start compatibly.

## A pole inside every proposed finite-speed domain

First take $\phi_v=0$, so $\beta=0$, and choose $Y_0\ne0$. The scalar is driven but drops out of the pressure. Set $\nu=C^2>0$. Taking the divergence gives the exact linear equation

$$
\mathcal K\ddot\chi-\mathcal B\nabla^2\chi-\nu\nabla^2\dot\chi=-\nabla^2 f .
$$

For real spatial wave vector $\mathbf k$, both nonzero-frequency roots have negative real parts when $|\mathbf k|>0$. This damping test does not establish a finite front speed.

Use the Laplace variable $s$ and continue the spatial Fourier variable to $\mathbf k=i\kappa\mathbf e_1$, $\kappa>0$. The retarded transfer function from $f$ to $\chi$ becomes

$$
\frac{-\kappa^2}{\mathcal K s^2-\nu\kappa^2s-\mathcal B\kappa^2},
\qquad
s_\pm=\frac{\nu\kappa^2\pm\sqrt{\nu^2\kappa^4+4\mathcal K\mathcal B\kappa^2}}{2\mathcal K}.
$$

The positive pole $s_+\sim\nu\kappa^2/\mathcal K$ lies inside $\operatorname{Re}s>\omega+c|\operatorname{Im}\mathbf k|$ for every finite $c,\omega$ at sufficiently large $\kappa$. A retarded kernel supported in a cone of speed $c$ and of exponential order $\omega$ would be analytic there by the decay of its transform integrand. No analytic continuation of a damped outgoing mode to a growing wave at large internal distance is required. The transformed outgoing wave decays in the internal direction for $s>0$.

Here is a direct finite-time proof. Take a nonnegative smooth nonzero $f$ supported in $|\mathbf x|\le R$ and $0<t_1\le t\le t_2$. If finite propagation held, at fixed $t>t_2$ the spatial transform of the response would be bounded by a polynomial in $\kappa$ times $\exp[\kappa(R+ct)]$. But the exact transformed solution is

$$
\widehat\chi(t,i\kappa\mathbf e_1)=
-\frac{\kappa^2}{\mathcal K(s_+-s_-)}
\int_{t_1}^{t_2}\!
\left(e^{s_+(t-\tau)}-e^{s_-(t-\tau)}\right)
\widehat f(\tau,i\kappa\mathbf e_1)\,d\tau .
$$

The integral has no sign cancellations. The prefactor in absolute value tends to $1/\nu$. The integrand is bounded below by $(e^{s_+(t-t_2)}-1)e^{-\kappa R}\int f(\tau,\mathbf x)\,d^3x$. Its growth contradicts the finite-speed bound at every such time. The same argument works before the earliest return on a finite first line with a compatible reflecting end, for example a Neumann end with the constant initial offset.

## A different obstruction when the derivative term disappears

Now set $\phi_v=\phi_*$ in the base model and choose $Y_0=-2B_*$. Then $C=0$, $d=-\beta$, and $b\beta\ne0$. Both pressure and scalar equations have the mixed coefficient $-b\beta$. The squared characteristic speeds $z$ of this linear subsystem satisfy

$$
(\mathcal B-\mathcal K z)(1-z)-(b\beta)^2z=0 .
$$

The left side is positive at zero, negative at one and positive for sufficiently large $z$. One characteristic therefore exceeds the wall light speed. The scalar mass and damping are lower-order terms in this limit. To see that the faster characteristic couples to a material probe, the numerator of the density response includes the scalar factor $s^2+|\mathbf k|^2+(1+b^2)s+m^2$ for real $\mathbf k$. Its principal part is nonzero at the faster root. For instance if the radiation normalization gives $\mathcal K=(b\beta)^2$, the two squared speeds are $(7\pm\sqrt{37})/6$.

Both examples use the exact endpoint law and unrestricted wavelengths. They give no experimental speed estimate or conclusion about a microscopic model with different high-frequency degrees of freedom.
