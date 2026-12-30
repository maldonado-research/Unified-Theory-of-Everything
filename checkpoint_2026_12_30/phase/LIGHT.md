# Can nearby clocks distinguish the clouds?

**Yes in a local, prepared experiment with transparent matter and geometric optics.** Even if we have no direct tidal instrument, there is a version of the test using the frequencies of radial light rays exchanged by neighboring freely falling clocks. Only short paths *inside* the cloud are considered. The leading difference for the pair in [the finite sphere](SPHERE.md) is cubic in initial distance. The difference in arrival times is quartic.

## A radial ray and two geodesic clocks

Use the spherical preparation $k=I$ on a core as in [the higher derivative calculation](HIGHER.md), with the same nonzero $\varepsilon$ for both clouds. Give all normal geodesic observers proper time zero at the prepared slice. Assume a sufficiently smooth, spherically symmetric Einstein–Vlasov evolution in a tube before caustics and a test ray whose energy has negligible effect. Label the observers by initial proper radial distance $s$, so that
$$
 ds_{\rm spacetime}^2=-d\tau^2+a(\tau,s)^2ds^2+R(\tau,s)^2d\Omega^2,
 \qquad a(0,s)=1,\qquad R(0,s)=r(s).
$$
The initial areal radius $r$ obeys $dr/ds=\sqrt F$. The radial unit vector $a^{-1}\partial_s$ is parallel along each observer. The curvature convention in [the tidal test](AXIAL.md) gives $\mathcal E_{rr}=-a_{\tau\tau}/a$. The two prepared metrics have equal initial $a$ and $a_\tau$.

Let the emitter at $s_0>0$ send an outward ray at $\tau=0$ to $s_0+\ell$, with $\ell>0$. Write $\nu$ for the photon frequency in each passing observer's frame. With affine parameter $\xi$, $\nu$ is proportional to $d\tau/d\xi$. The null and geodesic equations give
$$
 \frac{d\tau}{ds}=a,\qquad \frac{d\log\nu}{ds}=-a_\tau .
$$
The second identity follows from $\Gamma^\tau_{ss}=a a_\tau$. The angular scale does not enter either equation.

Use $\Delta$ for the second cloud minus the first. Suppose the original moments agree through order $2n-2$ on the core, $n\ge2$. Write $j(s)=\Delta\partial_\tau^{n-1}\mathcal E_{rr}(0,s)$. All lower derivatives agree by [the transport hierarchy](HIGHER.md). The curvature equation gives locally uniform expansions
$$
 \Delta a=-j(s)\frac{\tau^{n+1}}{(n+1)!}+o(\tau^{n+1}),\qquad
 \Delta a_\tau=-j(s)\frac{\tau^n}{n!}+o(\tau^n).
$$
These differences are at the same coordinates. For each actual ray, $\tau(s_0+z)=z+O(z^2)$. The arrival time difference up to $z$ is bounded by a constant times $\int_0^z [v^{n+1}+|\Delta\tau(v)|]\,dv$. Hence it is $O(z^{n+2})$ by Grönwall's inequality. Evaluating a common $a$ or $a_\tau$ on the two different paths contributes only $O(\ell^{n+3})$ after integration. We obtain
$$
 \boxed{\Delta\log\frac{\nu_{\rm rec}}{\nu_{\rm emit}}=
 \frac{j(s_0)}{(n+1)!}\ell^{n+1}+o(\ell^{n+1})},
 \qquad
 \boxed{\Delta\tau_{\rm rec}=
 -\frac{j(s_0)}{(n+2)!}\ell^{n+2}+o(\ell^{n+2})}.
$$
Whenever $j(s_0)\ne0$, the signs are opposite for sufficiently short links. The ratio of the arrival difference to $\ell$ times the log-frequency difference tends to $-1/(n+2)$. This checks the two observables against one another without the absolute normalization of the applied deformation. Smoothness is needed for these asymptotic statements, which do not follow from formal Taylor coefficients alone.

## A round trip with one clock

A freely falling mirror at the second station permits a return test without synchronizing two clocks. Assume instantaneous elastic radial reflection in its rest frame. Use path coordinate $z$ from zero to $2\ell$, with $s=s_0+\min(z,2\ell-z)$. Since $|ds/dz|=1$, the two ray equations keep their signs with $z$ in place of $s$ as the independent variable on each leg. The observed frequency is continuous at reflection. The same leading formulas hold with $2\ell$ in place of $\ell$, now with both comparisons at the emitting clock. This limit also requires the geometric optics scale to remain short compared with the link.

## A radial measurement suffices

Use the notation and matched lower moments of [HIGHER.md](HIGHER.md). At each radius put
$$
 S=(-1)^{n-1}(2n-3)!!\,\varepsilon^{n-1}\lambda N^{2n-3},
 \qquad T=\sum_{b=0}^{n-1}\binom{n-1}{b}u_b .
$$
The stress difference at derivative order $n-1$ is $S\operatorname{diag}(T,\Phi_n/2,\Phi_n/2)$, so the tidal trace reversal gives $2j/S=\Phi_n-T$. Take $L=r\partial_r$ in the **initial areal radius**. By the Jeans recurrence,
$$
 (L+2)u_b=(2n-2b-1)u_{b+1}-2b u_b .
$$
Summing with the same weights gives $(L+2)T=\Phi_n$. Indeed the coefficient of $u_b$ for $1\le b\le n$ is $\binom{n-1}{b-1}[2n-2b+1-2(n-b)]$. Thus, for $g=2j/S$,
$$
 g=(L+1)T,\qquad T(r)=\int_0^1 g(rt)\,dt,\qquad \Phi_n=g+T .
$$
Regularity removes the $1/r$ solution. The maximum error in $\Phi_n$ is bounded by twice the maximum error in calibrated $g$. [The integral inverse](HIGHER.md) then recovers the order-$2n$ contrasts. For an ideal continuum of clock links, equality of the frequency expansions through power $d+1$ therefore implies equality of the moments through order $2d$ in the core by induction. The [degree threshold](MOMENTS.md) applies with the same energy, support, exterior agreement and smoothness assumptions. This is a uniqueness test between matched models. Estimation of a high-order coefficient from finite lengths can be extremely ill-conditioned.

## A scale for the finite sphere

At $n=2$ the result is especially simple,
$$
 \lim_{\ell\to0}\frac{\Delta\log(\nu_{\rm rec}/\nu_{\rm emit})}
 {\varepsilon\lambda\,\ell^3}=\frac{\Delta A-\Delta C}{12}.
$$
The density multiplier here is evaluated at emission. With $\alpha=1/8$ versus zero, take the [tabulated](velocities.csv) per-unit difference $(A-C)/96$. The central limit is about $-1.757\times10^{-12}$ in the chosen units. The value at $x=1.010$ is about $+6.362\times10^{-13}$. At $x=1.055$ it is about $-2.497\times10^{-14}$. The signs refer to the normalized log of **received over emitted** frequency. In the convention $1+z=\nu_{\rm emit}/\nu_{\rm rec}$ the log signs reverse.

With no preparation the geometries agree at all times for the exact equilibria, so all these contrasts are zero. The null propagation check uses separate smooth example metrics to test the asymptotics. It does not evolve the Einstein–Vlasov system. The clocks and ray paths here are in matter. A spherical evolution with identical vacuum mass outside gives no gravitational radiation there. Nothing here guarantees a usable finite baseline or a measured signal. [Checks](check_light.py) use the radial symbol, the stored numbers and independent null integrations on smooth example metrics.
