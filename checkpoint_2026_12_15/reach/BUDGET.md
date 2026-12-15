# How much force can the stored energy support after a quiet start?

Choosing the phases at a turn can overestimate the range of local volume accelerations. In the example below the oscillator energies allow a local maximum if phases are free. **Every quiet history with those energies, the specified displacement, duration and variation instead gives a positive local acceleration at the chosen readout.** This is a necessary test on free evolution. The example uses an illustrative starting field already past the shoulder.

## A joint inequality

Use the [finite spectra](../../checkpoint_2026_12_14/net/SPECTRA.md), including all allowed independent errors. Along one material worldline put $s$ equal to backward conformal lag from readout and $h(s)=c g u$ at that lag. Suppose the oscillators started quiet at most $D$ conformal units earlier, $0<D\le5.5$. Pad $h$ by zero to fill the interval. Write
$$
 I=\int_0^D h(s)\,ds=\Delta G,\qquad M=\int_0^D |h(s)|\,ds,\qquad G_\phi=g.
$$
The terminal comoving energy $E$ and signed response $Z$ of the [oscillator model](../../checkpoint_2026_12_13/bath/ACTION.md) obey
$$
 \boxed{E\ \ge\ \frac{Z^2}{2(100.000014)}
 +\frac{(|I-Z/100|-0.0038 M)_+^2}{D+0.000028(D/2+0.01)^2}.} \tag{1}
$$
Here $x_+=\max(x,0)$. The first term represents the cost of the observed response. The second charges for displacement still unaccounted for by that response. The [displacement test](DISPLACEMENT.md) is useful for much larger variations. Equation (1) retains the duration and the phase information in a force reading. It permits any sign changes and spatial gradients, and uses the actual clock of each element, including when the shell contracts.

For comparison, with the ideal exponential on the same history write $z' =100(h_{\rm forward}-z)$ in forward time, $z(0)=0$, $Z=z(D)$. Then $I=Z/100+\int_0^D z$ and the accumulated work is $Z^2/200+\int_0^D z^2$. Cauchy–Schwarz gives the ideal version of (1), with denominators 200 and $D$ and zero subtraction inside the positive part. The finite proof below uses only endpoint records.

## Proof for the finite reservoir

Use the Euclidean vector $v(s)$ of pairs $\lambda_j(\cos\Omega_js,\sin\Omega_js)$ with the actual frequencies and couplings. The terminal vector $W=\int h(s)v(s)\,ds$ has squared norm $2E$ and $Z=W\cdot v(0)$. The kernel is $K(s-t)=v(s)\cdot v(t)$. Define
$$
 w=\tfrac12\int_0^D v(t)\,dt+\frac{v(D)+v(0)}{200},\qquad
 b=w-v(0)/100.
$$
Replacing $K$ by $K_0(s)=100\exp(-100|s|)$ gives $w\cdot v(s)=1$ on the whole interval by direct integration. Here and below an inner product for a comparison kernel means integrating that kernel against the same coefficient measures. Hence with $K_0$ the two vectors $b,v(0)$ are orthogonal and their squared norms are $D/2,100$.

First consider the unshifted infinite train. All images beyond the central exponential contribute at most $400\cdot2^{-49}$ in absolute value on the interval of lags. Removing the omitted modes subtracts a positive semidefinite kernel, since each term is an inner product of sine and cosine pairs. This step cannot increase any squared norm. On the retained modes a change in each cosine argument and weight costs at most $101(1+D)10^{-8}$ after summation. These bounds follow from [the spectrum estimates](../../checkpoint_2026_12_14/net/SPECTRA.md). The sum of the image and perturbation errors is below $0.000007$.

For any real $x,y$, the coefficient measure for $xb+yv(0)$ has total variation at most $|x|(D/2+0.01)+|y|$. Squaring this estimate gives
$$
 \|xb+yv(0)\|^2\le
 [D/2+0.000014(D/2+0.01)^2]x^2+100.000014\,y^2.
$$
For the mixed product $w\cdot v(s)$ the omitted modes do matter. Their total weight is below $0.373$ and their frequencies exceed 17000. Integrating a cosine over the interval with factor $1/2$ costs at most the reciprocal frequency. Including the two atoms and the other errors gives
$$
 |w\cdot v(s)-1|<0.373(1/17000+0.01)+0.000007(D/2+0.01)<0.0038.
$$
Therefore $|W\cdot b-(I-Z/100)|\le0.0038M$. Apply Cauchy–Schwarz to $W\cdot(xb+yv(0))$ and maximize the squared ratio over $(x,y)$ with the diagonal bound above. This yields (1). The construction uses the finite oscillator equations directly and needs no assumption about which gravitational history supplies $h$.

## An acceleration sign that phases alone would allow

Take $D=3.25$, $I=0.01675$, $M\le0.02$ and $E\le0.00008615$. At $Z=0.0255$ even the weaker version of (1) with $M=0.02$ has right side above $0.00008619$ and positive derivative with respect to $Z$. Convexity thus requires **$Z<0.0255$**. This bound applies even when the history lasts less than $D$.

As an oscillator benchmark take a single unshifted $T=6$ group of 16,384 pairs and $h=I/D$ constant. The exponential work is $(I/D)^2[D-(1-e^{-100D})/100]$. The finite work differs by at most $(I/D)^2 D\cdot0.001$ by the integrated kernel estimate, so this record meets the energy budget. Now rotate each pair to point entirely along the positive response direction with its norm intact. With $w_j=\lambda_j^2$ the resulting response is
$$
 Z_{\rm aligned}=I\sum_j w_j\frac{|\sin(\Omega_jD/2)|}{\Omega_jD/2}>0.028 .
$$
The first 300 positive terms suffice. The [checker](check_budget.py) reduces each sine to $[0,\pi/2]$ and uses a seventh-degree lower Taylor polynomial. The full numerical sum gives $E=0.0000860613$, $Z=0.005154$ before rotation and $Z_{\rm aligned}=0.028555$ after rotation. The aligned phases violate (1) for the stated budgets.

To translate to gravity, specify a [round slice at rest](../memory/NONLINEAR.md) with $a=4.6$, $c=a/4.7$, uniform $R=0.00037$, and $g=\sqrt8$. At the pole set $\phi=0.00725$, $u=I/(Dgc)$, $D_i\phi=0$, and physical spatial Laplacian $\Delta\phi=0.000067$. One analytic extension is $\phi(\chi)=0.00725+\varepsilon(1-\cos m\chi)$ with $3\varepsilon m^2=a^2\Delta\phi$ and integer $m\ge2$. Both preparations can use the same positive $Q=c^4R-E$. For the constant drive prescribe the start field $\phi(\chi)-I/g$ on the smooth branch. This shifted initial field and the labels are independent of the original cutoff data.

At the pole, $e=V+u^2/2+R$, $p=-V+u^2/2+R/3$ and the local derivative of one third of the expansion satisfies
$$
 \mathcal D\Theta=e-e^2-3p-3ep-a^{-2}
  -\frac{g\,\Delta\phi}{4c^4R}Z.
$$
The geometric part is about $0.00374605$. Equation (1) implies $\mathcal D\Theta>0.00018$ for every matching quiet history. The rotated data instead give $\mathcal D\Theta<-0.00015$. The same stress and individual energies can hide this sign distinction if one ignores how the state was reached.

The constant drive demonstrates compatibility with the oscillator equations alone. Its prior field and clock are prescribed and need not solve the free gravitational or scalar equations. The exclusion holds for any free solution meeting the budgets and readout conditions. It neither proves such a solution exists nor excludes a reversal for other energy, duration, displacement, geometry or spatial gradients.
