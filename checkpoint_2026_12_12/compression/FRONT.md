# No finite propagation cone for the ideal compression law

This is a test of the retarded, linearized equations on the **moving** sphere. We use smooth local forcing and initially zero perturbations of the reservoirs. It does not infer a signal speed from the damping rate of a Fourier mode.

**Claim.** Take any smooth post-illumination interval satisfying the [outgoing assumptions](EQUATIONS.md). At an interior time with $K>0$ and $C\ne0$, the linear material response to a local force has no finite wall propagation speed if the continuum law holds at arbitrarily small scales. The background need not be static. The result concerns a prescribed metric. A cutoff or additional short-distance dynamics can invalidate its premise.

## An estimate uniform in harmonic order

Reset proper time to zero on that slice. On a short interval assume $a,K$ and $\mathcal D_0(t)=C(t)^2/[K(t)a(t)^2]$ are bounded below by positive constants and all required coefficients are bounded. Write $W=K\delta\theta$ and $z=(\delta\phi,\delta u,\delta r,\delta D,\delta M)$ for a single scalar harmonic. With $\lambda=\ell(\ell+2)$ and $k^2=\lambda/a^2$ the equations read

$$
\begin{aligned}
\dot W&=-\lambda\mathcal D_0(t)W-5HW+\lambda\,\pi(t)z/a^2+S,\\
\dot z&=A(t)z-k^2 e_u\delta\phi+b_\theta(t) W/K,\qquad
\delta\dot\phi=\delta u .
\end{aligned}
$$

The row $\pi$ includes the scalar force subtraction. The source $S$ is a spatial divergence. It can be supplied by a spatial gradient force in the momentum equation. Its work is quadratic in perturbations in the background rest frame, so it adds no linear energy source.

First consider the homogeneous propagator with $W(0)=W_0$, $z(0)=0$. This is an intermediate kernel for Duhamel's formula. The physical test below starts with zero data. Put $E^2=|z|^2+k^2|\delta\phi|^2$. The two terms proportional to $k^2\delta u\,\delta\phi$ cancel, while $(k^2)^{\displaystyle\cdot}=-2Hk^2$. Thus $\dot E\le c(E+|W|)$ in the upper derivative sense with $c$ independent of $\ell$. If $M_t=\sup_{0\le s\le t}|W(s)|$, then $E(s)\le c_1 t M_t$ for $s\le t$.

In the first equation the propagator of the diffusion term is $\exp(-\lambda\int_s^t\mathcal D_0)$, and

$$
\int_0^t\lambda e^{-\lambda D_{\min}(t-s)}\,ds\le 1/D_{\min},\qquad
D_{\min}=\inf\mathcal D_0>0.
$$

It follows that $M_t\le |W_0|+c_2 t M_t$. Shorten the time interval to absorb the last term. In particular the $W$-to-$W$ propagator differs from the heat propagator by at most $c_3 t$ in each harmonic. The estimate is uniform also for a later starting slice. By orthogonality it holds in operator norm on mean-zero $L^2(S^3)$, with error proportional to elapsed time. Smooth sources therefore give the same bound after integration against their $L^1_t L^2_x$ norm. This comparison controls the feedback of the canonical scalar and both material channels.

## Probe with compatible initial data

Use geodesic normal coordinates around a point on the unit sphere. Take smooth nonnegative nonzero functions $f,\psi$ of compact support in $\mathbb R^3$, with their supports separated by a distance greater than 3. At scale $\epsilon$ put

$$
f_\epsilon(x)=\epsilon^{1/2}f(x/\epsilon),\qquad
\psi_\epsilon(x)=\epsilon^{-3/2}\psi(x/\epsilon).
$$

Extend by zero outside the chart. Then $\|\Delta f_\epsilon\|_2$ and $\|\psi_\epsilon\|_2$ stay bounded. Set $s_*=1/\mathcal D_0(0)$ and take $\zeta$ smooth, nonnegative, nonzero and supported strictly inside $(0,s_*/2)$. Apply

$$
S(t,x)=\epsilon^{-2}\zeta(t/\epsilon^2)\Delta f_\epsilon(x).
$$

Here $\Delta$ is the unit-sphere Laplacian. This is the effect of adding $a\epsilon^{-2}\zeta\nabla f_\epsilon$ to the right of the vector momentum equation. It has zero spatial mean and uniformly bounded $L^1_t L^2_x$ norm as a source for $W$. All string, field and material perturbations vanish before the probe. The local outgoing solution generates the necessary endpoint waves. There is no independent preparation at a remote point. One may multiply the whole source by any small positive constant at each scale.

At time $\epsilon^2 s_*$ the pairing $\langle\psi_\epsilon,W\rangle$ differs from its heat value by $O(\epsilon^2)$. The heat value has the limit

$$
\int dr\,\zeta(r)\iint dx\,dy\ \psi(x)f(y)\,
\Delta_{\mathbb R^3}G_{\mathcal D_0(0)(s_*-r)}(x-y),
\qquad G_\sigma(z)=(4\pi\sigma)^{-3/2}e^{-|z|^2/(4\sigma)} .
$$

For example the sphere heat kernel at angular distance $\rho$ is
$$
\frac{e^\sigma}{(4\pi\sigma)^{3/2}}\sum_{j\in\mathbb Z}
\frac{\rho+2\pi j}{\sin\rho}\exp[-(\rho+2\pi j)^2/(4\sigma)] .
$$
This follows by differentiating the periodic one-dimensional Gaussian sum and dividing by $-2\pi\sin\rho$, with the factor $e^\sigma$ shifting the eigenvalues from $(\ell+1)^2$ to $\ell(\ell+2)$. On the scaled supports the nonzero images are exponentially small. The integrated heat time divided by $\epsilon^2$ tends uniformly to $\mathcal D_0(0)(s_*-r)$, the rescaled volume tends to Euclidean volume and the Laplacian can initially act on $f_\epsilon$ before integrating by parts. This gives the displayed limit.

It is strictly positive. Indeed $\Delta G_\sigma=(|z|^2-6\sigma)G_\sigma/(4\sigma^2)$, the scaled time is at most 1 and $|x-y|>3$. Any bounded speed on this smooth metric would instead give zero for all sufficiently small $\epsilon$, since the angular distance is of order $\epsilon$ and the available time is of order $\epsilon^2$. A nonzero local divergence of momentum also requires a response of the material in that region.

The [flat-wall calculation](TUBE.md) gives a separate exact example. The [harmonic calculation](CORRECTION.md) tests attenuation and its first finite-order correction on the earlier histories. Neither the mode samples nor a possible speed inferred from a single ratio of moduli is the support argument above. No evidence of faster-than-light propagation in nature is implied.
