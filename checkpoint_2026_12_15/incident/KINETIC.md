# When does a conserved stress have particle moments?

The [source test](SOURCE.md) permits stresses with tension. Any positive particle distribution has **nonnegative radial pressure**. We can meet this stronger requirement by changing the stationary population. The price is explicit control of its velocities. There is a further obstruction if an ordinary isolated gas must do the same job.

Work to first order about vacuum in the core. Factors of the common small amplitude $\delta>0$ multiplying all densities are suppressed. Since the particle distribution starts at order $\delta$, its geodesic transport uses the unperturbed metric to this order. Use a smooth switch and a smooth compatible pulse as in the existence argument. The numerical polynomial smoothing is only a finite-regularity illustration.

## Why circular motion alone can fail

Take the switched longitudinal metric $qh$ of the [source test](SOURCE.md). At the initial slice suppose the compact scalar master displacement is nonzero. The spatial potential $F=L(D\Omega+f\partial_r\Omega/r)$ then cannot vanish identically. Otherwise a homogeneous first-order radial equation with zero exterior data would force the displacement to vanish. Pick a radius where $F$ is nonzero, and take the switch short enough that $F$ stays nonzero there. In an orthonormal frame the coefficient of $q''(T)$ in the radial pressure $\kappa_5^2 S_{\hat r\hat r}$ is
$$
 \frac{h_{\hat r\hat r}-\sum_{\rm spatial}h_{\hat j\hat j}}{2f}
 =-\frac{3F}{f}\,\mathbb S_\ell .
$$
This is the two-time-derivative part of the linearized Einstein tensor. All terms proportional to $q$ cancel by the vacuum equation. If the radial pressure vanished identically, the resulting homogeneous first-order ODE for $q'$ at that radius would prevent the switch. At some time its nonzero harmonic changes sign on the sphere. Circular streams supply no radial pressure to compensate the negative part, regardless of their number.

## A stationary population with room to change its velocities

In pure anti-de Sitter gravity take future unit-mass geodesics with energy $E$ and angular momentum magnitude $L$. Choose turning radii $a<b$. Then
$$
 E^2=(1+a^2)(1+b^2),\qquad L^2=a^2 b^2,\qquad
 (\partial_\tau r)^2=E^2-(1+r^2)(1+L^2/r^2)
 =\frac{(r^2-a^2)(b^2-r^2)}{r^2}.
$$
Use a smooth nonnegative bump $f_0(a,b)$ on these constants of motion. For example let it be positive for $4.65<a<4.67$, $4.6905<b<4.692$ and zero outside. This is a spherically symmetric, stationary collisionless distribution with zero net radial current. It stays inside the prespecified donor during the early calculation if the donor radius exceeds $4.692$. It fills an open set of velocities of both radial signs at every point of a compact source strip with $4.67<r<4.6905$. For the central example the data can be tapered smoothly on the inner side above $4.68$ and the switching interval can be shorter than $0.00003$ in core static time. Use a cloud with appropriate turning radii whenever there are strict margins. The initial cost of such a taper need not be close to the minimum in [the energy calculation](MINIMUM.md).

## Positive particle moments and local conservation

At a spacetime point use the invariant mass-shell measure $dP=d^4p/p^{\hat0}$ in a local orthonormal frame. Stack the five entries $p^{\hat a}$ and the fifteen distinct products $p^{\hat a}p^{\hat b}$ in a real column $b(p)$. The matrix
$$
 G(r)=\int f_0 b b^t\,dP
$$
is strictly positive definite on the source strip. Indeed no nonzero linear combination of those components vanishes on an open velocity set. By real analyticity it would vanish on the whole future unit hyperboloid. Changing $\mathbf p$ to $-\mathbf p$ removes all odd terms, variation at fixed speed makes the spatial quadratic part isotropic, and varying the speed then gives a polynomial in $p^{\hat0}$ whose three coefficients must vanish. The mass-shell relation involves a nonzero constant and gives no dependence among these twenty functions. The [rank check](check_kinetic.py) also gives a finite exact witness.

Set $d=(0,S^{\hat a\hat b})$ with the same order and the stress from the chosen switch. Define
$$
 g=f_0\, b^t G^{-1}d,\qquad f_{\rm part}=A f_0+g.
$$
Use $g=0$ off the strip, taking a margin around the support. This prescription is independent of the local choice of tangential axes by covariance of the moment map. Compactness, the strictly positive least eigenvalue on the strip, and bounded velocities there give a finite bound on $|g|/f_0$ wherever $f_0>0$. Choose $A$ larger than that bound. Now $f_{\rm part}\ge0$ and
$$
 \int p^a g\,dP=0,\qquad \int p^a p^b g\,dP=S^{ab}.
$$
The total particle current remains the stationary one and the total stress is a spherical positive background plus the desired angular source. It automatically satisfies the dominant energy condition. The spherical radial pressure is now positive in the interior of the cloud. To first order the mass relation $M'=2\kappa_5^2r^3\rho/3$ and the exterior dust retuning still apply, with the new spherical density. The zero-radial-pressure formula for the interior lapse no longer applies. The required $A$ can be large. The small-amplitude limit must be taken after fixing it.

This defines a **prescribed redistribution** $C=\mathcal L_{\rm geo}g$ in the geodesic transport equation, where $\mathcal L_{\rm geo}$ is the mass-shell Liouville operator. Taking its first two moment equations gives $\int C\,dP=0$ and $\int p^b C\,dP=0$ because the current correction is zero and $S$ is conserved. This says nothing about microscopic event rates. The distribution and the forcing have been designed using the target. No coupling to the measured receiver history is required or possible during the [early interval](DELAY.md).

## Two obstructions for an isolated gas

For binary collisions with a fixed regular classical Boltzmann kernel, the collision operator is quadratic in the distribution. On a fixed interval $C_{\rm bin}[\delta f]=\delta^2 C_{\rm bin}[f]$ for fixed $f$. Thus the term linear in $\delta$ evolves by free transport even **without** a condition on its final state. A stationary $A f_0$ cannot produce the required perturbation at that order. This conclusion assumes finite collision integrals and a regular expansion with fixed rates. It does not apply automatically with a separate background medium, density-dependent scaling of the rates, or time intervals increasing as the dilution grows. See the [kinetic references](SOURCES.md).

A second argument applies even at finite collision rates if the source is required to reset completely.

Suppose that the gas obeys an autonomous collision equation with an entropy current determined by the distribution, nonnegative local entropy production, and equality only when the collision term vanishes. These are the relevant hypotheses of the classical Boltzmann H-theorem for reversible binary collisions with detailed balance. Require no entropy flux through a spatial boundary surrounding the support. The construction has the **same entire distribution** $A f_0$ before and after the switch. Assume a valid entropy inequality including at zero density, with $0\log 0=0$ for the entropy density. The static geometry then gives identical total gas entropy on both slices. Integrating the entropy inequality forces the production to vanish everywhere, hence the collision term is zero. Free transport from $A f_0$ leaves it stationary, contradicting a nonzero $S$.

Thus even matching number, stress, positivity and conservation does not complete a dynamical model. An irreversible source could leave a different distribution with the same stress but changed entropy, or exchange entropy with additional degrees of freedom. Neither possibility is constructed here. The obstruction concerns the particular closed cycle and stated collision law. It does not rule out all physical emitters.
