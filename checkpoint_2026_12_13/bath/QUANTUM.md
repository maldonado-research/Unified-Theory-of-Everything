# How quiet can a quantum bath be?

For a **prescribed** scalar history the oscillator bath reproduces the deterministic mean work. Individual energy measurements fluctuate even in the vacuum. The Drude spectrum imposes a lower bound on their relative spread. During a monotone climb to the model's scalar crest, asking for an rms spread below 1% requires an effective action quantum per reference volume below $9.1674\times10^{-11}$ in model units. The 1% target is an illustration. Its relevance to gravitational stability is unknown.

## Finite oscillators first

Use the [material action](ACTION.md) with conformal time $d\eta=dt/c$, $c=a/4.7$, and write $f=dG(\phi)/d\eta$. Take $G(0)=0$, $dG/d\phi=\sqrt{\gamma(\phi)}$. Here $f$ denotes the driving velocity in the bath calculation only. Let $L>0$ be the conformal observation interval. Each mode has frequency $\Omega_k>0$, real coupling $\lambda_k$ and conformal energy density
$$
H_k=\tfrac12(p_k^2+X_k^2),\qquad X_k=\Omega_k q_k-\lambda_k G .
$$
Thus $X_k=-Y_k$ in the notation of the action. For a homogeneous mode over reference volume $\mathcal V$, take $[q_j,p_k]=ih\delta_{jk}$, with $h=\hbar/\mathcal V$ after conversion to the model's action-density units. Equivalently, the conformal energy is $\mathcal V\sum H_k$ and the canonical momentum is $\mathcal V p_k$. The model has no established conversion of $h$ to physical units. The physical density from the bath scales as $c^{-4}\sum H_k$.

Measure the mode energies at the beginning and end in their respective shifted bases. Let $W$ be the change of the **conformal energy density** in these two measurements. This excludes the redshift of undriven modes. The initial state is a product of mode ground states or thermal states of the initial Hamiltonian, with no initial mean displacement relative to their centers. The oscillator frequencies remain constant in conformal time.

Suppress the mode index. From $X'=\Omega p-\lambda f$ and $p'=-\Omega X$,
$$
A=\frac{X+ip}{\sqrt{2h\Omega}},\quad
A(L)=e^{-i\Omega L}A(0)+\beta,\qquad
\beta=-\frac{\lambda e^{-i\Omega L}}{\sqrt{2h\Omega}}F(\Omega),\quad
F(\omega)=\int_0^L f(s)e^{i\omega s}ds .
$$
In an initial number state $n$, the final number $A^\dagger(L)A(L)$ has mean $n+|\beta|^2$ and variance $(2n+1)|\beta|^2$. The off-diagonal amplitudes connect to the two adjacent levels. The conditional mean change is independent of $n$, so the variance of the measured difference averages these conditional variances. The zero-point term cancels in each difference. The change does not fix the absolute vacuum stress in a gravitational equation.

Write $\vartheta=k_B T_{\rm conf}/\mathcal V$ in the same energy-density units, and
$$
m_\vartheta(\omega)=
\begin{cases}
h\omega,&\vartheta=0,\\
h\omega\coth[h\omega/(2\vartheta)],&\vartheta>0 .
\end{cases}
$$
This factor is $h\omega(2\langle n\rangle+1)$ for the thermal occupation $\langle n\rangle=(e^{h\omega/\vartheta}-1)^{-1}$ at positive temperature. The mean work contribution is $E_k=\lambda_k^2|F(\Omega_k)|^2/2$ and its variance is $E_k m_\vartheta(\Omega_k)$. A finite bath therefore obeys $\operatorname{Var} W\ge h\Omega_{\min}\mathbb E W$. Thermal states also give $\operatorname{Var} W\ge2\vartheta\mathbb E W$ since $z\coth z\ge1$. Thermal initial energy and pressure would have to enter a self-consistent shell calculation.

## A bound specific to the continuum

Take the spectral limit $\sum_k\lambda_k^2\delta_{\Omega_k}\to J(\omega)d\omega$ with
$$
J(\omega)=\frac{2\Lambda^2}{\pi(\omega^2+\Lambda^2)},\qquad
e(\omega)=\tfrac12 J(\omega)|F(\omega)|^2 .
$$
Here $e(\omega)$ denotes a spectral work density. Interpret the integrals as limits of finite sums on restricted bands followed by removal of the cutoffs. Then
$$
E=\mathbb E W=\int_0^\infty e(\omega)d\omega,\qquad
\operatorname{Var} W=\int_0^\infty m_\vartheta(\omega)e(\omega)d\omega .
$$
For a real, nonzero, piecewise smooth drive of bounded variation on $[0,L]$, set $S=\int_0^L|f|\,d\eta$. The bound $|F|\le S$ caps the spectral density at $C=S^2 J/2$. Hence $0<E<\Lambda S^2/2$ with strictness because $F$ decays at high frequency. Choose
$$
x=\frac{\pi E}{\Lambda S^2},\qquad
\omega_*=\Lambda\tan x,\qquad
\int_0^{\omega_*} C(\omega)d\omega=E .
$$
At fixed $E$ the smallest first frequency moment permitted by this cap is obtained by filling the lowest frequencies first. Indeed $(\omega-\omega_*)[e(\omega)-C(\omega)\mathbf 1_{\omega\le\omega_*}]\ge0$ pointwise, and the difference in brackets integrates to zero. Since $m_\vartheta(\omega)\ge h\omega$, direct integration gives
$$
\boxed{\frac{\operatorname{Var} W}{E^2}
\ \ge\ \frac{\pi h}{S^2}\frac{-\log\cos x}{x^2}
\ >\ \frac{\pi h}{2S^2}.}
$$
The second derivative of $-\log\cos x-x^2/2$ is $\tan^2 x$. This is a necessary bound. The minimizing spectral box in the enlarged class need not be attainable by a finite drive. As a scale check, taking $f=S\Lambda e^{-\Lambda\eta}$ from zero to infinite time gives $E=\Lambda S^2/4$ and vacuum variance $h\Lambda^2S^2/(2\pi)$ by elementary integration.

### The duration can strengthen the bound

The cosine transform of $J$ is $\Lambda e^{-\Lambda|\eta|}$. By symmetrizing the double integral for $E$,
$$
Z'=\Lambda(f-Z),\qquad Z(0)=0,\qquad
E=\int_0^L Z f\,d\eta=\int_0^L Z^2d\eta+\frac{Z(L)^2}{2\Lambda}.
$$
This explains why the classical work agrees with the quantum mean. For monotone $G$, Cauchy–Schwarz on the function and its endpoint gives
$$
S^2=\left(\int_0^L Z\,d\eta+Z(L)/\Lambda\right)^2
\le (L+2/\Lambda)E,\qquad x\ge\frac{\pi}{\Lambda L+2}.
$$
The factor $-\log\cos x/x^2$ increases on $(0,\pi/2)$. Its derivative has the sign of $x\tan x+2\log\cos x$, which starts at zero and has positive derivative $(x-\sin(2x)/2)/\cos^2 x$.

For the [specified scalar profile](../../checkpoint_2026_12_12/autonomous/MODEL.md) one has $S=0.0012$ on a monotone climb from zero to the crest, since $\gamma=1$ up to that point. Take $L$ from the start of the climb, omitting any initial rest. Requiring $\sqrt{\operatorname{Var}W}/E<0.01$ gives the following necessary ceilings rounded upward.

| $\Lambda L$ | Required upper bound on $h$ |
|---:|---:|
| 0.1 | $3.9549\times10^{-11}$ |
| 1 | $7.2518\times10^{-11}$ |
| 10 | $9.0619\times10^{-11}$ |
| Unrestricted | $9.1674\times10^{-11}$ |

The relative spread is unchanged by multiplying the measured work by a prescribed final $c^{-4}$. These statements concern energy transfer into the bath. An uncertainty in the shell radius or the probability of a bounce would require a backreacting theory.

## Two distinct cutoff problems

- **High frequencies.** The instantaneous vacuum variance of the generalized force $\sum\lambda_k X_k$ through frequency $U$ is $h\Lambda^2\log(1+U^2/\Lambda^2)/(2\pi)$. This diverges even though the mean memory kernel is finite. For the integrated work, put $B=|f(0^+)|+|f(L^-)|+\operatorname{TV}_{(0,L)}f$. Integration by parts gives $|F|\le B/\omega$. The discarded mean above $U$ is at most $\Lambda^2B^2/(3\pi U^3)$. As $m_\vartheta\le h\omega+2\vartheta$, the discarded variance is at most $\Lambda^2B^2[h/(2U^2)+2\vartheta/(3U^3)]/\pi$. An instantaneous jump of $G$ would violate the drive assumptions.
- **Low frequencies.** The work moments converge near zero since $|F|\le S$. In contrast, the vacuum mean excitation count relative to the **final shifted ground state** has density $e(\omega)/(h\omega)$. For a nonzero net shift it behaves as $|G(L)-G(0)|^2/(\pi h\omega)$. A finite low-frequency cutoff matters when discussing particle counts or vacuum overlaps. This is not a prediction of observable particle production. At finite time the displacement relative to the original basis contains a compensating term $\lambda[G(L)-G(0)]/\sqrt{2h\Omega}$ that cancels the leading low-frequency displacement.

## A rapid-response limit depends on how the drive ends

Consider a fixed real drive $f$ over $[0,L]$ as $\Lambda$ increases. Take $f$ absolutely continuous with derivative of bounded variation in the interval. Parseval's identity and dominated convergence give $E\to\int_0^L f^2 d\eta$. The quantum spread has a different limit if the readout occurs while the field is moving. Write $f_0=f(0^+)$ and $f_L=f(L^-)$. Two integrations by parts give
$$
|F(\omega)|^2
=\frac{f_0^2+f_L^2-2 f_0 f_L\cos(\omega L)}{\omega^2}
+O(\omega^{-3}) .
$$
In the vacuum variance integral the nonoscillating high-frequency factor is
$$
\int_{1/L}^\infty \frac{\Lambda^2}{\omega(\omega^2+\Lambda^2)}\,d\omega
=\tfrac12\log(1+\Lambda^2L^2).
$$
The cosine term stays bounded uniformly in $\Lambda$ by monotonicity of the positive weight and boundedness of the integrated cosine. The remainder is bounded by a constant times the integral of $1/\omega^2$ at high frequency. The low-frequency interval is bounded by $|F|\le S$. At fixed $\vartheta$ the thermal correction is at most $2\vartheta E$. Consequently
$$
\operatorname{Var}W=\frac{h}{\pi}(f_0^2+f_L^2)\log(\Lambda L)+O(1)
\qquad (\Lambda L\to\infty).
$$
Thus a readout at a positive-speed crest crossing can retain sensitivity to the high-frequency response even when the mean has converged. With both endpoint velocities zero, $F=O(\omega^{-2})$ and the variance has a finite limit. The order here is to take the continuum work moments first at each finite $\Lambda$, then vary $\Lambda$ along a **fixed** history. A finite mode bandwidth, a different readout or a field history changing with $\Lambda$ needs its own analysis.

The [checker](check_quantum.py) verifies the oscillator identities, representative number-state matrix elements, spectral integrals, duration factor and interval bounds for the table. The continuum argument uses the specified Drude weights. Any finite replacement should use its actual mode sums. The [previous thermal controller](../response/NOISE.md) instead assigned a prescribed center to a single noisy response variable and optimized a rotation at readout.
