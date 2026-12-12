# First correction to the short-time attenuation

Consider the [compression equations](EQUATIONS.md) on the prescribed moving background after the pulse and before an echo. Take a smooth interval within one branch of the interaction. Write $z=(\phi,u,r,D,M)$, $\dot z=f(z,\theta)$ for the local, spatially uniform material and scalar equations. Hold the metric fixed in perturbations, including the coefficient $3H$ of scalar friction. The background itself evolves. Write $p$ for the material pressure, $K=r+p$, $F$ for the scalar force, and $\partial_\theta p=-C^2$. At a starting time $t_0$ assume $K_0>0$, $C_0\ne0$. Define

$$
b_\theta=\partial_\theta f,\qquad
\pi=\partial_z p-F e_\phi^T,\qquad
k^2=\frac{\ell(\ell+2)}{a^2},\qquad
\varepsilon=\frac{K_0}{C_0^2 k_0^2}.
$$

Here $e_\phi,e_u$ select the first two state components. The material momentum divergence $W=K\delta\theta$ obeys

$$
\dot W=-5HW+k^2(\pi\delta z-C^2\delta\theta),\qquad
\delta\dot z=f_z\delta z+b_\theta\delta\theta-k^2 e_u\delta\phi .
$$

Set $\delta z(t_0)=0$ and $\delta\theta(t_0)=1$. Use $s=(t-t_0)/\varepsilon$, $X=W/K_0$, $\mathbf{y}=\delta z/\varepsilon$ and $\lambda=(a_0/a)^2$. The scaled momentum equation is

$$
X'=-5\varepsilon HX-\lambda\frac{C^2K_0}{C_0^2K}X+
\varepsilon\lambda\frac{\pi \mathbf{y}}{C_0^2}.
$$

The scalar spatial term is regular in this limit. Indeed $\mathbf{y}_\phi'=\varepsilon \mathbf{y}_u$ because $\dot\phi=u$. Writing $\mathbf{y}_*=\mathbf{y}_\phi/\varepsilon$ gives $\mathbf{y}_*'=\mathbf{y}_u$ and the spatial term in $\mathbf{y}_u'$ is $-\varepsilon^2 k^2 \mathbf{y}_*=-\varepsilon\lambda K_0 \mathbf{y}_*/C_0^2$. The scaled linear system has smooth coefficients down to $\varepsilon=0$ on $0\le s\le1$. Its leading solution is $X=\exp(-s)$ and $\mathbf{y}=b_{\theta,0}[1-\exp(-s)]$.

Let $\kappa=\dot K_0/K_0$ and $\kappa_C=\dot C_0/C_0$, using derivatives along the background. Since $\lambda C^2K_0/(C_0^2 K)=1+\varepsilon s(2\kappa_C-\kappa-2H_0)+O(\varepsilon^2)$, the coefficient $X_1$ of $\varepsilon$ in $X$ satisfies

$$
X_1'+X_1=[-5H_0+s(2H_0+\kappa-2\kappa_C)]\exp(-s)
+\frac{\pi_0 b_{\theta,0}}{C_0^2}[1-\exp(-s)],\qquad X_1(0)=0.
$$

Integrating with factor $\exp(s)$ and multiplying by $K_0/K(t_0+\varepsilon)$ gives

$$
\boxed{\displaystyle
\exp(1)\,\delta\theta(t_0+\varepsilon)=
1+\varepsilon\left[-4H_0-\frac{\kappa}{2}-\kappa_C+
(\exp(1)-2)\frac{\pi_0 b_{\theta,0}}{C_0^2}\right]+O(\varepsilon^2).}
$$

In the notation of the material equations $\pi_0 b_{\theta,0}=T_0 L_0-\mathcal B_0$, where $\mathcal B$ is the negative of the pressure derivative on the $(r,D,M)$ components contracted with the same components of $b_\theta$. The [independent calculation](harmonic_independent.py) checks this coefficient using complex-step differentiation and an evolving background. The expansion is local at fixed initial state as $\ell$ grows. The leading term can be inaccurate at a finite harmonic, especially where $C_0$ is small. The calculation gives no uniform estimate across a switch, a zero of $C$ or $K$, or the arrival of a reflected wave.
