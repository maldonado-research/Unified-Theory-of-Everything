# Can waves distinguish clouds with identical timing?

**In the static zero-radial-pressure model, yes, with calibrated input data.** The [optical calculation](../budget/INVERSE.md) left a one-parameter ambiguity on an interior interval. Two tensor degrees provide an integral strictly sensitive to that parameter, even with an unknown radial shear modulus. The theoretical distinction can be much smaller than realistic error levels.

Assume the total mass, spherical donor and receiver trajectory, time units and the relation between launch radius and arrival time are known. Take a regular interval in the cloud with known optical rate $D=f/(N\sqrt F)$, $f=1+r^2$, either supplied or reconstructed by differentiating the radius-time map. Require $F>0$, calibrated outgoing **rescaled** wave profiles, zero incoming radiation ahead and the same instantaneous, degree-independent $G(r)$ for both tensor modes. Retain the [direct window and boundary laws](PROPAGATION.md). The result requires a family of probes or the equivalent causal response operator. One time series at one degree is insufficient for the reconstruction given here.

## What the receiver can read from a short pulse

Use the labels of [the forward problem](PROPAGATION.md). Here $D$ denotes the optical factor, so write $D_d$ for the dust trace. Let $P(t)$ be the prepared initial value $\Psi(0,-U_i(t))$ indexed by nominal arrival time. The output $B/2$ is obtained from the signed wall harmonic $h$ by multiplying by $a^{3/2}/2$. The response on a short interval ending at $t$ has a direct term and an integrated tail,
$$
 B(t)/2=P(t)+\int_{t-\epsilon}^t {\cal K}_k(t,s)P(s)\,ds .
$$
In particular the regular part on the arrival diagonal is
$$
 \boxed{\displaystyle
 K_k(t)={\cal K}_k(t,t)=\gamma_d+\gamma_w
 -\frac{\dot U_i}2\int_{X_s}^{X_d} V_{i,k}\,dX
 -\frac{\dot U}2\int_{X_{\mu d}}^{X_{\mu w}} V_{o,k}\,dX_\mu .}
$$
The lower limit $X_s=-U_i(t)$ is the initial point. The dust and wall in the limits belong to this same ray.

For a direct proof use bounded continuous potentials and regular timelike boundaries on the finite window. On the support of a unit-height pulse of duration $\epsilon$, integration in the outgoing label of $4\Psi_{UV}=-V_k\Psi$ changes the freely traveling wave by $O(\epsilon)$ along the outgoing strip, whose other extent is uniformly bounded. The reflected traces can be order one but occupy strips of advanced-label width $O(\epsilon)$ next to the moving boundaries. No reflection from the wall reaches the dust in this interval. The integral form uses bounded fields without differentiating $P$, as in [the solver](waves.py). The suprema are bounded by a constant times $\|P\|_\infty$ by absorbing the $O(\epsilon)$ potential and boundary integrals, first at the dust and then at the wall. Thus $D_d=P+O(\epsilon)$, $B=2P+O(\epsilon)$ and $J_o=O(\epsilon)$ at the dust, where the gap was initially quiet.

In the integral of the outgoing derivative along any such ray, replace the field by $P(s)$. The error is $O(\epsilon)$, including the short reflected strips. Use $dV=2\,dX$ there. The donor gives the additional term $\gamma_d P$ in $I_o$ and the wall gives $\gamma_w P$ in $\dot B/2$. Integrating in the arrival label yields the boxed coefficient, with remainder $O(\epsilon^2)$ for Lipschitz coefficients after freezing them at $t$. Equivalently the Volterra series on a sufficiently short interval converges by iteration of these bounded integrals. To read $K_k(t)$ use a smooth nonnegative bump vanishing at the endpoints. Divide the remaining $B(t)/2$ by its input area and take $\epsilon$ to zero. This leading term is exact in background mass and requires no weak-potential approximation. Prescribing shorter pulses at fixed height can be energetically expensive. Linear amplitudes may be scaled down before taking the ratio.

## Separating geometry from shear

For two modes let $\Delta k=k_2-k_1\ne0$ and $\Delta K=K_{k_2}-K_{k_1}$. The boundary terms, explicit density and unknown modulus cancel in the difference. In the core the potential difference is $\Delta k\, N^2/r^2$. In vacuum $N^2dX=dr$. Adding the known part of the dust collar out to the fixed reference radius $R_e$ gives
$$
 J(r_s)=\frac{-2\Delta K/\Delta k-\dot U(1/R-1/a)}{\dot U_i}
             +\frac1R-\frac1{R_e}
       =\int_{r_s}^{R_e}\frac{E(r)}{r^2}\,dr,\qquad E=N/\sqrt F.
$$
Consequently two endpoint measurements determine $\mathcal J=J(l)-J(h)$ for $l<h$ in the known band. If the entire function is supplied, $E=-r^2 J'$ and $F=f/(DE)$ recover both metric functions even if radial pressure is allowed, under the same local tensor law. Differentiation of noisy data can be unstable.

For $p_r=0$ one can avoid differentiating $J$. Write $C=1/(r^2 f)$, $Y=D^2$. The [optical first integral](../budget/INVERSE.md) is $(m C^2Y)'=C Y'$ for the enclosed mass $m$. With the lower-end mass $z$ unknown,
$$
 m_z(r)=m_0(r)+w(r)z,\quad w=\frac{C(l)^2Y(l)}{C(r)^2Y(r)}>0,\qquad
 \mathcal J(z)=\int_l^h\frac{dr}{r^2D(1-Cm_z)} .
$$
Here $m_0$ solves the known integral with zero anchor, independently of whether that trial is physical. The derivative is
$$
 \mathcal J'(z)=\int_l^h\frac{Cw}{r^2D(1-Cm_z)^2}\,dr>0 .
$$
There is at most one admissible anchor. For nonnegative trial masses a lower slope bound is obtained by deleting $(1-Cm_z)^2$ from the denominator. An error in $\mathcal J$ at fixed $D$ is divided by at least that lower bound to bound the anchor error. This says nothing about robustness of estimating $D$ or the pulse limit itself. A recovered profile must satisfy the optical boundary constraints, mass monotonicity, the total mass cap and $F>0$.

Once $m$ is known, the individual $K_k$ give the potential columns $A_k(r_s)=\int_{X_s}^{0}V_{i,k}\,dX$ by subtracting the gap and adding the collar. In the band,
$$
 A_k(l)-A_k(h)=\int_l^h E
 \left[\frac{15}4+\frac{k+3/4}{r^2}+\frac{9m}{4r^4}+(2\chi-1/2)\rho\right]dr .
$$
For constant $\chi=G/\rho$ solve this scalar equation whenever $\int E\rho\,dr>0$. Use $\int E\rho\,dr=(3/2)\int E r^{-3}\,dm$ to avoid a numerical density derivative. For a varying $\chi$ this gives a weighted average. This reconstruction determines no scalar compression modulus. [Two explicit materials](SCALAR.md) illustrate why.

## Resolution and a failure test

- [Short pulse check](check_diagonal.py). At $t=0.00075$ in A static, the predicted $K_2$ and $K_{20}$ (subscripts here denote degrees) for $\chi=1/4$ are 1.51953221 and 1.48940561 per unit wall time. Shrinking the pulse from $8\times10^{-5}$ to $3.125\times10^{-7}$ in factors of four reduces the largest absolute error across four examples from $3.33\times10^{-4}$ to $1.31\times10^{-6}$ or less. Linear extrapolation from the two shortest durations has error below $6\times10^{-9}$.
- [Reconstruction](check_identify.py). Use A static from $t=0.0001$ to $0.00075$ and 801 supplied optical samples. The lower-radius anchor is 0.0585813312. The numerical column derivative is about $2.8471\times10^{-7}$ per unit mass. With ideal diagonal data the maximum mass error is below $2\times10^{-11}$ and the recovered shear ratios agree with $0,1/4,1/2$ to within $10^{-8}$. These numbers test inversion of generated data.
- Replace the ideal diagonal inputs by **12 propagated pulses**, two degrees at two endpoint times and three durations $8,2,0.5$ in units of $10^{-6}$. Keep the supplied radial optical data. Extrapolate the degree contrasts quadratically to zero duration with 120 intervals per pulse. The anchor estimate is 0.058580949 and maximum mass error about $3.84\times10^{-7}$. This small error still violates a [necessary optical bound](PRECISION.md). A second, interior interval passes that test. This numerical example uses a smooth part of the response. The convergence argument only requires the first-order limit.
- Apply the test to the [earlier pair](../budget/check_inverse.py) with identical travel over an interior interval. The mean mass split is about $-1.35\times10^{-8}$ and the two-mode integral split just $-5.89\times10^{-15}$. We evaluate the difference by subtracting the rational integrands algebraically before quadrature. Its strict sign follows from the positive slope. The 12-pulse example cannot resolve a split this small. An actual timing or waveform experiment would need an explicit noise and bandwidth model.

These results use the initial wave as a controlled probe. They do not identify the source mass from the single expansion observation proposed in the synchronization calculation.
