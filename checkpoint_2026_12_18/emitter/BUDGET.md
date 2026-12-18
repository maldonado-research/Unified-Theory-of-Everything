# From oscillator cost to spherical mass

It is possible to go beyond the exponent of the preparation cost. We can determine the leading coefficient for the **least supporting mass in the stated design**, including angular maximization. Here the density is a design variable. The readout gain $g_c$, cell length $L$, stationary budget fraction and prescribed metric per unit amplitude are fixed. In particular the factor 16 below comes from keeping at least half of the oscillator budget in the spare. It is a design choice.

Work on a fixed compact radial interval strictly inside the region $\eta=1$, with a margin containing the support of the switch for all sufficiently small $b$. Write $A(T,r,\Omega)$ for the full coefficient of $q''$ in the physical stress $S$, **after division by** $\kappa_5^2$. Assume the uniform regularity of the [cost calculation](COST.md) and set
$$
 a(r)=\max_{\Omega\in S^3}\|A(0,r,\Omega)\|_{\rm F}.
$$
Let $\mathfrak M(b)$ be the infimum of the first-order spherical mass coefficient over the smooth switches and supporting profiles allowed in [the action](ACTION.md), for this given target. With $\mu_c/\delta=(2\kappa_5^2/3)\int r^3\rho\,dr$ to first order, we obtain
$$
 \boxed{
 \lim_{b\downarrow0} b^7\mathfrak M(b)=
 \frac{32\kappa_5^2 L}{3\pi^2g_c^2}\,100800
 \int r^3 a(r)^2\,dr .}
$$

Indeed the two sufficient preparation margins adopted as requirements in this design read
$$
 \rho(r)\ge16 f(r)\max\!\left\{\sup_\Omega E_s,\,
 \sup_{\Omega,T}\|S\|_{\rm F}\right\}.
$$
In the first term $f=N^2$ cancels the proper-frequency redshift exactly. The triangle inequality for the rescaled second derivative at an angle maximizing $a$ gives the lower bound
$$
 b^7\rho(r)\ge
 \frac{16L}{\pi^2g_c^2}\,[a(r)-Cb]_+^2
 \int_0^1|Q^{(4)}|^2ds
$$
with uniform $C$, including at zeros of $a$. Integrating and using the sharp polynomial bound gives the lower limit. For the upper limit first fix a smooth switch arbitrarily close to optimal. The same estimate from above with $a(r)+Cb$ gives an envelope. The stress contribution after scaling is uniformly $O(b^5)$. The envelope can be majorized by smooth positive radial functions with arbitrarily small additional integral. For instance mollify the continuous maximum on a slightly larger interval and add its uniform approximation error times a bump equal to one over the support. A fixed positive baseline with flat edges can be added with negligible scaled cost. This lets one keep the taper and its [stress correction](TENSION.md) outside the active region and take a smooth square root everywhere in the interior. Take $b$ to zero before sending the switch error to zero. This argument uses the **same** time switch at every angle and radius.

For the [single scalar mode](PRESSURE.md) the leading tensor has only radial and tangential diagonal entries, so
$$
 a(r)^2=\frac{\max_\Omega |Y|^2}{(\kappa_5^2)^2}
 \left[\left(\frac{3F}f\right)^2+\frac{3(C+2F)^2}{f^2}\right]_{T=0}.
$$
Here $C$ denotes the radial metric potential. The angular integral used in the numerical test does not perform this maximization. A nonzero master displacement of compact support gives positive integrated cost. If $F$ vanished identically the reconstruction would give a homogeneous first-order radial equation for $O$ with zero data outside the support, forcing zero displacement.

The cancellation of redshift here concerns only the explicit lapse in the oscillator budget. The reconstructed metric still contains the geometry. Evaluating the full integral requires choosing a smooth interior continuation and harmonic normalization. Nothing in this result fixes a physical mass in kilograms, a minimum for other sources or a finite-amplitude limit.
