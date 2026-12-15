# Oscillator records constrain how far the field has moved

A quiet start at the original field value puts a lower bound on the oscillator energy needed to reach a specified field, even for highly nonmonotone paths. This excludes the two [time-reversed preparations](../memory/TRANSLATION.md) from a broad class of launches. It also restricts the [phase examples](../memory/NONLINEAR.md). None of these restrictions excludes other states with the same sign of local acceleration.

## A norm bound for one history or its difference from another

Use the [finite spectra](../../checkpoint_2026_12_14/net/SPECTRA.md), including the independent frequency and squared coupling errors. Let $G(0)=0$, $G_\phi=g(\phi)$ and start with all oscillators quiet. Write $s$ for conformal lag from the readout, $h(s)=c g u$ evaluated at that lag, extended by zero before the start of driving. Require support in $0\le s\le D=5.5$. By the [oscillator equations](../../checkpoint_2026_12_13/bath/ACTION.md),
$$
 W_j=Y_j+i\pi_j=\lambda_j\int_0^D h(s)e^{i\widetilde\omega_j s}\,ds,\qquad
 \Delta G=G(\phi_{\rm end})-G(\phi_{\rm start})=\int_0^D h(s)\,ds .
$$
For any integrable $h$,
$$
 \boxed{|\Delta G|\le 1.75\,\|W\|_2 +10^{-36}\int_0^D |h(s)|\,ds .}                    \tag{1}
$$
Here $\|W\|_2=\sqrt{2E}$ for comoving oscillator energy $E$. By linearity the same bound holds for differences of two histories with the same spectrum, even if their clocks differ. Use the **norm of the pair differences** then. The estimate uses only the first 16,384 pairs in each group. It needs neither the gravitational equations nor a bound on derivatives of the drive.

## Consequences for the two preparations

* **Time-reversed pulses.** In the target, $\phi\ge\phi_b$ everywhere. The [reference speed bound](../memory/NONLINEAR.md) puts $u_b>0.00065$ on the final interval from proper time 1.97 to a turn later than 2.85, already past the shoulder. From $\phi=0$ to the crest the change in $G$ is 0.0012. Beyond the shoulder $g=\sqrt8$. Thus from the original quiet start any path to the target, even with reversals, has $\Delta G>0.0012+\sqrt8(0.00065)(2.85-1.97)>0.00281$. If the total variation of $G$ is at most $10^{31}$, (1) forces **$E>1.27\times10^{-6}$**. Both driven preparations have **$E<5.1\times10^{-7}$**. Matching even that total energy is impossible within the stated duration and variation, regardless of the chosen phases or passive labels. The preparations themselves start at an already displaced field. This is why their small energy is possible.
* **Displaced quiet initial data.** At the [numerical marker example's](SERIES.md) starting field $\phi=0.006$, any history from $\phi=0$ requires $\Delta G\ge0.0012+\sqrt8(0.006-0.00123)>0.01465$. For the same duration and variation bounds one needs $E>3.49\times10^{-5}$. Thus a quiet initial state there is a separate preparation. Reproducing its later signs by a launch with nonzero oscillator energy remains a different question.
* **Reversing all pairs.** A putative path from zero to the reference pole field with every pair negated relative to the homogeneous reference would have a sum of the two drives with zero terminal pairs and integral exceeding 0.00562. This contradicts (1) if both drives have variation budgets as above.
* **Spatially identical pairs.** The phase preparations have the same oscillator record at each spatial point within a given shell. On the profile $\phi_b+\varepsilon(1-\cos m\chi)$ compare $\chi=0$ to $\pi/m$. Quiet histories from the same initial field ending with this profile need
$$
 1.75\|W(\pi/m)-W(0)\|_2\ge 2\sqrt8\,\varepsilon-10^{-36}(I_1+I_2)
$$
where $I_i$ are their respective variations of $G$. At $\varepsilon m^2=0.024$, $2\le m\le10^{16}$ and $I_i\le1$, the norm must exceed $0.077/m^2$. The pointwise spectrum must be the same. This test allows all modes to change and complements [the single low-mode test](../memory/PHASE.md).

The large budget $10^{31}$ illustrates the slack in the inequality. It is not an estimate for a solution. The result concerns exact data in the model. There is no proposal to measure a very small residual by floating point subtraction.

## Constructing the estimating polynomial

For one group of fraction $\alpha$, take $5.994\le T\le6.006$, $\omega_j=(2j+1)\pi/T$, $|\widetilde\omega_j-\omega_j|\le10^{-8}$, $N=16384$. Put $x=s-D/2$ and work on $[-T/2,T/2]$. We construct real coefficients $a_j$ such that
$$
 \sup_{|x|\le D/2}\left|1-\sum_{j<N}a_j\cos(\widetilde\omega_j x)\right|<10^{-36},
 \qquad \left(\alpha\sum_{j<N}a_j^2/\lambda_j^2\right)^{1/2}<1.75 .                \tag{2}
$$
Multiply by $h(s)$ and integrate. The real projections of $e^{-i\widetilde\omega_j D/2}W_j/\lambda_j$ are the needed moments. Cauchy–Schwarz gives (1) for a single unit group. For a mixture, weight each group's approximant by $\alpha$ and add. The combined squared coefficient norm is below $1.75^2\sum\alpha$.

**Window.** Convolve the indicator of $[-2.87,2.87]$ with 72 copies of the unit-integral box of half-width $1/600$ to form $B$. It equals one on $[-2.75,2.75]$, vanishes outside $[-2.99,2.99]$, and lies between zero and one. The derivative is the difference of two disjoint translates of the smoothed box, so $\|B'\|_1=2$, $\|B'\|_\infty\le300$. With Fourier convention $e^{-ikx}$,
$$
 |\widehat B(k)|=\left|\frac{2\sin(2.87 k)}{k}
      \left(\frac{\sin(k/600)}{k/600}\right)^{72}\right|
 \le\frac2{|k|}\left(\frac{600}{|k|}\right)^{72}\quad(k\ne0).
$$
For an even input $v$ expand $Bv$ in $\cos(\omega_j x)$ with coefficients $A_j(v)=(2/T)\int Bv\cos(\omega_jx)\,dx$. These are the even Dirichlet modes on the interval. The inputs below are finite trigonometric sums or a constant, so the expansions converge absolutely. Parseval gives $\|A(v)\|_2\le\sqrt2\|v\|_\infty$ and $\sum\omega_j^2A_j(1)^2\le(2/T)\int |B'|^2\le1200/T$.

**Leakage.** Start with $v=1$ or a cosine at a nominal or perturbed index below $M$. Keep $M+2048$ nominal frequencies. At an omitted index $j$ every Fourier argument in the product formula has absolute value at least $j-M$, by spacing $2\pi/T>1.04$. For the constant use $M=0$. The sum of omitted coefficient magnitudes in either case is below
$$
 2\sum_{n\ge2048}600^{72}n^{-73}
 \le \frac2{72}(600/2047)^{72}<10^{-39}.
$$

**Frequency correction.** Start with $v_0=1$. For $r=0,\ldots,7$ let $a^{(r)}$ be $A(v_r)$ truncated to $2048(r+1)$ terms, padded by zeros. Put
$$
 v_{r+1}(x)=\sum_{j<N}a_j^{(r)}
     [\cos(\omega_jx)-\cos(\widetilde\omega_jx)] .
$$
On the plateau, $v_r$ is the sum with the perturbed frequencies and coefficients $a^{(r)}$, plus $v_{r+1}$ and the omitted tail. Since $|x|\le3.003$ even on the full interval,
$$
 \|a^{(0)}\|_1\le64,\qquad
 \|v_{r+1}\|_\infty\le3.003\times10^{-8}\|a^{(r)}\|_1,\qquad
 \|a^{(r+1)}\|_1\le q\|a^{(r)}\|_1,\qquad q=0.0000055,
$$
using $\sqrt{2N}$ in the last step whenever $r+1\le7$. Summing the eight expansions gives $a=\sum_{r=0}^7 a^{(r)}$. The error is at most
$$
 10^{-39}(1+2\cdot64/(1-q))+3.003\times10^{-8}\cdot64q^7<10^{-36}.
$$

**Norm.** The allowed weights satisfy $\alpha/\lambda_j^2\le1.502(1+\omega_j^2/10000)$ and $|\lambda_j|>0.0047\sqrt\alpha$ for $j<N$. Parseval bounds the first term in the weighted norm by $\sqrt{1.502(2+1200/(5.994\cdot10000))}<1.743$. All corrections together add at most $\sqrt2(3.003\times10^{-8})64/[0.0047(1-q)]<0.0006$. This proves (2).

The [rational checker](check_displacement.py) tests the constants and a numerical example of the moment inequality. Only the analytic estimates establish the approximation error in exact arithmetic.
