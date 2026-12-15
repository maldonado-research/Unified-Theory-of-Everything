# Moving the pulse while preserving every oscillator energy

**Correction in Edition 39.** The radiation label increment below now includes the reference oscillator energy. See the [energy balance and launch restrictions](../reach/LABELS.md).

**There are prescribed histories from quiet oscillators that give identical individual oscillator energies, identical total stress on the final slice, and opposite local volume changes there.** The main pulses differ by a translation of one conformal time unit. Small signed corrections at the endpoints make one history the time reverse of the other and enforce the free scalar equation at the final slice. The distinction arises from phase changes across the **whole** spectrum, consistent with the [low-frequency restriction](PHASE.md).

We solve a driven material problem up to a slice and the analytic free equations locally from its data. This does not construct a self-consistent pulse launch. During the driving interval the scalar motion and volume clock are supplied, and no coupled gravitational history is asserted. In particular the imposed scalar path need not satisfy the free field equation before the final slice.

## Prescribed data and two pulses

Use the [round slice construction](NONLINEAR.md) at the reference finite turn with the same radius $a_b$, number density $n_b$ and clock $c_b=n_b^{-1/3}$. Prescribe
$$
 u=0,\qquad \phi=\phi_b+\varepsilon(1-\cos m\chi),\qquad
 \varepsilon m^2=0.024,\quad m\ge2,\qquad R_*=R_b+10^{-6}.
$$
Here $m$ is an integer. Set $w=|D\phi|^2$ on the physical sphere. Then $w<0.000007$ and $|D^2\phi|\le3\varepsilon m^2/a_b^2<0.0035$ using $|\sin m\chi|\le m\sin\chi$. We have $0.0000024<R_*<0.000511$ since the trigger label at the turn is at least $0.0000024$.

Use backward conformal lag $s\in[0,L]$, $L=1.004$, and let $f=c_b g\mathcal D\phi$ with $g=\sqrt8$. We hold the clock fixed in the driven problem. Take a positive pulse of area $P=10^{-4}$ supported on $[0.001,0.003]$,
$$
 p(s)=\frac{30P}{0.002}z^2(1-z)^2,\qquad z=(s-0.001)/0.002 ,
$$
zero elsewhere. Its maximum is $0.09375$. Put $B(s)=s(1-s/\delta)^2$ for $0\le s\le\delta=10^{-5}$, zero elsewhere on the lag interval. Thus $B(0)=0$, $B'(0)=1$ and $\int B=\delta^2/12$. At each spatial point take the two continuously differentiable drives
$$
 f_1(s)=p(s)+v_1 B(s)+v_2 B(L-s),\qquad f_2(s)=f_1(L-s).
$$
The older main pulse has lags from 1.001 to 1.003. Both drives vanish at the endpoints. Their common integral gives the same initial field $\phi-\int_0^L f_j ds/g$, with the whole path given by replacing $L$ by the desired lag. The bounds below give $\int|f_j|<0.000100001$. Both paths stay on the post-shoulder branch since $u_b(t)>0.00065$ along the reference for at least the last $2.85-1.97$ proper units.

For quiet initial pairs, write $W_{ij}=Y_{ij}+i\pi_{ij}$ at the event for oscillator $i$ and drive $j$. The [causal solution](../../checkpoint_2026_12_13/bath/ACTION.md) gives
$$
 W_{ij}=\lambda_i\int_0^L f_j(s)e^{i\Omega_i s}\,ds,\qquad
 W_{i2}=e^{i\Omega_i L}\overline{W_{i1}} .
$$
Thus every mode has identical energy for both preparations, for arbitrary real frequencies. Equality of these energies gives no equality of their real projections in $Z_j=\sum_i\lambda_iY_{ij}$.

## Matching the endpoint scalar acceleration

The free field equation at zero expansion gives
$$
 \mathcal D u_j=F_j-V'(\phi)+D^2\phi+\mathfrak a_j\cdot D\phi,\quad
 \mathfrak a_j=\frac{3F_j}{4R_*}D\phi,\qquad F_j=-g c_b^{-4}Z_j .
$$
Here $D$ on spatial functions denotes the physical spatial derivative. Since $f'_j(0)=-g c_b^2\mathcal D u_j=v_j$, impose
$$
 v_j=g c_b^2(V'-D^2\phi)+A Z_j,\qquad
 A=8 c_b^{-2}\left(1+\frac{3w}{4R_*}\right).
$$
Let $K$ be the [finite kernel](../../checkpoint_2026_12_14/net/SPECTRA.md). Its maximum absolute value is below 101. The vector $Z$ is the sum of the main pulse response and
$$
 \begin{pmatrix} b&d\\d&b\end{pmatrix}v,\qquad
 b=\int_0^L K(s)B(s)\,ds,\qquad d=\int_0^L K(s)B(L-s)\,ds .
$$
The constant part of the right side for $v$ has magnitude below $0.033+27.5(101P)$ componentwise, since $A<27.5$ and $|V'|<0.008$. The absolute row sums of its linear part are below $27.5(2)(101)\delta^2/12$. Inverting gives a unique analytic spatial choice with $|v_j|<0.32$, changing either $Z_j$ from the main pulse response by less than $5.4\times10^{-10}$.

With $E=\sum_i |W_{ij}|^2/2$, we get $E<101(0.000100001)^2/2<0.00000051$. Keep the other reference labels and increase the advected radiation label $r_0$ by $E_b+c_b^4\,10^{-6}-E>0$, where $E_b$ is the reference comoving oscillator energy already included in $R_b$. This identical spatial choice in both cases realizes the prescribed uniform $R_*$ including the interaction energy. It can be made at the start of the driven problem since the radiation label is conserved. The label combination $Q$ stays constant along each worldline after the shoulder. The internal work and material energy equations are obeyed on the supplied clock. All spatial data are analytic functions of $\cos\chi$, so the canonical one-form restricted to the initial rest slice is an exact spatial gradient. The local analytic extension in [the sign test](NONLINEAR.md) applies to either preparation.

## Size and sign at the pole

For the recent main pulse the kernel integral error below $0.001$ against the exponential, multiplied by its maximum drive, costs at most $0.00009375$. Hence
$$
 Z_1\ge100e^{-0.3}P-0.00009375-5.4\times10^{-10},\qquad F_1<-0.0194 .
$$
On the older pulse interval $|K|<0.00006$. Indeed, the unshifted omitted tail in each unit-weight group is at most $0.0000228/|\sin(\pi s/T)|$ with the sine above $0.49$. The infinite image sum costs less than $400\cdot2^{-100}$ there. Independent weight and frequency errors cost at most $101(1+L)10^{-8}$ pointwise by the cosine difference bound. Averaging preserves these estimates. Thus $|Z_2|<0.00006 P+5.4\times10^{-10}$ and $|F_2|<2.2\times10^{-8}$.

At the pole the change in the scalar kinetic density is $k=-u_b^2/2$ with $|k|<10^{-6}$ since $c_b^3 u_b<0.001214$. Write $r=10^{-6}$ for the material density increase. Then the change in $\mathcal L=R^{(4)}/6$ at the pole is
$$
 -(2+5e_b+3p_b)k-3(e_b+p_b)r-4k^2-6kr-2r^2 .
$$
Its absolute value is below $0.000005$. Using equation (1) of the sign test gives
$$
 (\mathcal D\Theta_j)_{\rm pole}=
  \mathcal L_{\rm pole}-a_b^{-2}+\frac{3(0.024)F_j}{4R_*a_b^2},
 \qquad
 \boxed{(\mathcal D\Theta_1)_{\rm pole}<-0.024,\qquad
        (\mathcal D\Theta_2)_{\rm pole}>0.00224.}
$$
Over the rest of the sphere the same potential and gradient bounds as in the sign test give $\mathcal L-a_b^{-2}>0.00186$. Both total volumes therefore still have local minima. The [checker](check_translation.py) verifies the time-reversal identity, endpoint corrections and sign estimates.

This example distinguishes two questions. Quiet oscillator driving alone permits the paired final records. Whether the free coupled evolution from the original incoming pulse can generate such records and spatial gradients is open.
