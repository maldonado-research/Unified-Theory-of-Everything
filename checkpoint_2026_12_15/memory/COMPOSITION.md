# Can equal total coupling hide a later response?

**Yes, even for an initially quiet reservoir.** Changing the distribution of couplings over frequencies while preserving their squared sum can leave many derivatives of the pressure unchanged at activation. A finite example preserves the first 256 even moments of the spectrum. On a prescribed history its contribution to the oscillator force is extremely small throughout the time available to send a wave to the donor and receive it by the turn. It becomes distinguishable in exact arithmetic later on that same history.

The [HDblast comparison](RELATED.md) motivates a composition change at fixed total strength. The onset calculation follows the **coupled linear equations**. At later times we first compare the **direct inputs with the drive and geometry held fixed**. An exact identity then gives a lower bound on at least one of the two material signals even with feedback. No bound on amplification or observable gravity follows.

## An extra material label

Keep the [finite oscillator action](../../checkpoint_2026_12_13/bath/ACTION.md), scalar potential, loading and leakage. Add a passive label $b_*$ carried by the same number current, with a conjugate multiplier in the current term as for the other labels. Replace the constant squared couplings by
$$
 \lambda_j^2=w_j+b_* v_j>0,\qquad \mathcal D b_*=0 ,
$$
with fixed frequencies. Take the positive square roots. At contact prescribe $b_*=\epsilon Q(\omega)$ with real scalar harmonic $Q$ of degree $\ell\ge2$, $\max|Q|=1$. This label is supplied with the material, has no independent energy, undergoes no production or mixing during loading and is not reset at cutoff. The conjugate multiplier obeys $n\mathcal D\beta_*=-R_{b_*}$. At the quiet start one can take $\beta_*=0$. Prescribe the usual common normal flow on the zero-inertia branch. No change to the number marker, incoming radiation, initial free modes, geometry or velocity is made. These are assumptions about an extension of the material.

At fixed labels the current dependence of $R$ remains $n^{4/3}$, hence $P_{\rm mat}=R/3$. The energy equation gains no work from $R_{b_*}\mathcal D b_*$. The force term retains $-gZ/c^4$, where $g=\sqrt{\gamma(\phi)}$, $c=n^{-1/3}$, $Z=\sum_j\lambda_j Y_j$. Before the starter activates, the oscillators remain at rest with $G(0)=0$, so the label supplies no stress or scalar force and the trigger time is unchanged. On each worldline the direct variation of the memory kernel is
$$
 \delta K(z)=\sum_j v_j\cos(\Omega_j z).
$$
Throughout, $\delta$ denotes differentiation at $\epsilon=0$ with $Q$ suppressed. A spatial composition pattern is an extra source of structure in the material. This construction gives no spontaneous breaking of spherical symmetry.

## Order of first response

Let $i$ denote activation in the uniform reference, $\tau=t-t_i$ in receiver proper time, $u=\dot\phi$, and $u=A_2\tau^3/3+O(\tau^4)$ as in the [starter calculation](../pulse/MARKER.md). Suppose the first nonzero kernel variation at zero lag is
$$
 D=\delta K^{(2k)}(0)=(-1)^k\sum_j v_j\Omega_j^{2k},\qquad k\ge0.
$$
In particular $k\ge1$ for fixed squared sum. Assume right-hand expansions on the smooth branch just after activation at fixed degree and finite spectrum. On the unperturbed history $f=gcu$, $d\eta=dt/c$, so $f\,d\eta=g u\,dt$. Convolving $\delta K$ with this drive gives, at leading order,
$$
 \delta Z_{\rm direct}
  \sim \frac{2A_2 g_i D}{c_i^{2k}(2k+4)!}\tau^{2k+4},\qquad
 \delta u\sim-\frac{2A_2 g_i^2 D}{c_i^{2k+4}(2k+5)!}\tau^{2k+5}.
$$
Here $g_i=1$. The first coefficient follows by integrating $(\tau-s)^{2k}s^3$ from zero to $\tau$. The second follows from the scalar acceleration with the direct input. For power counting, put $m=2k+4$. A force of order $m$ induces velocity and field variations of orders $m+1,m+2$. In the [shifted wall equations](../pulse/TRANSFER.md) the coefficients on the right are bounded. The induced velocity enters the oscillator response under one integral. Clock variation multiplies the already small background drive. The starter has bounded label derivatives, and the store variations from this force require integration and vanish at onset. Hence no feedback term supplies another force at order $m$.

In more detail, $\delta R$ begins with the integral of $-A_2\tau^2\delta u-u\delta F$, where $\delta F$ is the direct force, giving $-u\delta u$ at leading order. Thus the total density cancels at order $m+4$ while $\delta p$ retains $2u\delta u/3$. With $r=2k+8$ and
$$
 C=\frac{4 A_2^2 g_i^2 D}{9 c_i^{2k+4}(2k+5)!},
$$
the comoving pressure, total momentum in shifted coordinates and comoving total density start as
$$
 p_c\sim-C\tau^r,\qquad J\sim\frac{C\tau^{r+1}}{r+1},\qquad
 \Delta\sim\frac{q_i C\tau^{r+2}}{a_i^2(r+1)(r+2)}.
$$
Indeed $p_c=\delta p+\dot p J/h$ with positive enthalpy $h$. For $q=\ell(\ell+2)-3+6\mu/a^2$, the [master and conservation equations](../scalar/MASTER.md) give
$\dot\Delta+3H\Delta=qJ/a^2+h H Y/(2a^3)$,
$\dot z=\beta\dot Y-6aqJ$, and $\dot Y=-z+O(Y)$ at the quiet front, where the incoming characteristic is an integral of the emitted field. Therefore
$$
 Y\sim\frac{6a_i q_i C\tau^{r+3}}{(r+1)(r+2)(r+3)} .
$$
The metric lapse and shift are $O(\tau^{r+2})$ and the potential derivative is $O(\tau^{r+1})$. This closes the preceding power count since metric terms in $\delta R$ first contribute at order $r+2$. The orders differ from the pressure onset at order five for a [number marker](../pulse/MARKER.md).

For $N$ known distinct frequencies, these results also give an ideal uniqueness test. If two label perturbations have identical pressure coefficients through order $2N+6$, their difference must annihilate each of the first $N$ even moments. The Vandermonde matrix on the distinct squared frequencies is invertible. This concerns the full sequence of one-sided coefficients in a noiseless linear problem. With repeated frequencies only sums over equal frequencies can be recovered.

## A delayed input with a finite spectrum

Take one [allowed group](../../checkpoint_2026_12_14/net/SPECTRA.md) at $T=6$ with $N\ge16384$ and no frequency shifts. Set $y=\pi z/6$, $k=256$ and $\epsilon=10^{-6}$. Choose the following variations for $0\le j\le k$, zero otherwise, with binomial coefficients outside their range taken as zero.
$$
 v_j=\frac{(-1)^j}{4^k}\left[\binom{2k}{k-j}-\binom{2k}{k-j-1}\right],\qquad
 \delta K(z)=\cos y\,\sin^{2k} y .
$$
The identity follows by expanding powers of $\exp(iy)$. The [arithmetic check](check_composition.py) bounds every $|\epsilon v_j|/w_j$ by $2.9\times10^{-9}$. This is within the numerical weight allowance at each element. Earlier homogeneous turn proofs apply to the reference. A spatial variation needs the additional material law above. In this example $D=(2k)!(\pi/6)^{2k}$, so the linear comoving pressure, density and wall master field first appear at powers 520, 522 and 523. Those local orders do not determine their amplitudes at the turn.

## A limit to extrapolating early measurements

At a positive harmonic peak compare the memory output on one fixed unperturbed history,
$$
 R_Z(\eta)=\epsilon\int_0^\eta \delta K(\eta-s)f(s)\,ds .
$$
This difference is exact for a prescribed drive because the kernel is linear in squared weights. Use $0\le f\le0.162$ and $\int_0^{0.046} f\,d\eta\ge0.00123$ from the [expansion estimate](../../checkpoint_2026_12_14/tensor/ECHO.md). Before the turn $0.966<c\le1$. The [two-shell timing bounds](../return_wave/GEOMETRY.md) put the last launch that can receive a radial reply by the minimum before $t=0.713$, hence $\eta<0.739$. The minimum itself is after $\eta=2.85$.

* Through $\eta=0.739$, $\sin^2 y<0.15$ for all contributing lags. Thus $|R_Z|<1.5\times10^{-218}$.
* Through $\eta=2$, $\sin^2 y\le3/4$ gives $|R_Z|<3.4\times10^{-39}$.
* At $\eta=2.8$ the kernel contribution is nonnegative over the whole past. For lags in $[2.754,2.8]$ one has $0.104<\cos y<0.13$ and $\sin^2 y>1-0.13^2$. The early drive alone gives
$$
 R_Z(2.8)>10^{-6}(0.00123)(0.104)(1-0.13^2)^{256}>1.6\times10^{-12}.
$$

Consequently a rule that recovers $Z(2.8)$ from the output history through $\eta=0.739$ for both spectra on this same drive, without being given the weights, needs a Lipschitz constant exceeding $10^{206}$ in the supremum norm. The construction illustrates ill-conditioning even with all frequencies prescribed. The absolute late difference is still small on the exhibited scale. The inequalities concern the direct oscillator input only. They leave open the total response once the field, material clock and gravity react.

## A consequence when the trajectory can change

Follow the material element initially at the same positive harmonic peak in two solutions. Start each local clock at cutoff with quiet oscillators and use $d\eta=d\tau_{\rm proper}/c$ on that worldline. Compare readings at the **same numerical value of each material clock**, without imposing equality of radii, drives, lapse or trajectories. Suppose both solutions exist through $\eta=2.8$ on that worldline with the stated material law. The reference drive is $f_0$ and the other drive is $f_\epsilon$, with $f=g c\,\mathcal D\phi$ in both. Subtract the exact local convolutions,
$$
 Z_\epsilon-Z_0=R_Z+K_\epsilon*(f_\epsilon-f_0),\qquad
 R_Z=\epsilon\,\delta K*f_0,\qquad K_\epsilon=K+\epsilon\,\delta K .
$$
The finite weight bound above gives $\int_0^{2.8}|K_\epsilon|\le1.001$ by the [short-lag estimate](../../checkpoint_2026_12_14/net/SPECTRA.md). Consequently
$$
 |Z_\epsilon(2.8)-Z_0(2.8)|+1.001\sup_{0\le s\le2.8}|f_\epsilon(s)-f_0(s)|
 >1.6\times10^{-12}.
$$
Thus at least one of those two absolute differences in model units exceeds $7.99\times10^{-13}$. Feedback could cancel the direct contribution to $Z$ only by changing the drive. The same argument applies to the linearized convolution with $K$ on the drive variation, multiplying both first variations by $10^{-6}$ and using an essential supremum across joins. This test requires the two local signals with matched clocks. It does not establish finite-amplitude existence, identify which signal changed, or lower-bound a density or gravitational echo.
