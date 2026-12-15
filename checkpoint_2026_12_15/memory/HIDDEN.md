# Same stored energy and zero force, then opposite returns

**Two prescribed drives leave the finite reservoir with equal positive energy and zero response at the end of preparation. The later responses have opposite signs.** For the single 16,384-mode group at period parameter six, the normalized response stays below $2.3\times10^{-18}$ in magnitude for the next three units of material time. Two units later its magnitude exceeds $0.593$. This contrast survives the allowed frequency and weight errors with weaker bounds.

This is a test of [the material reservoir](../../checkpoint_2026_12_13/bath/ACTION.md) with a supplied history. It isolates a return signal from the internal oscillator phases from [the gravitational return](../return_wave/00_READ_FIRST.md) between two shells. No gravitational wave or autonomous shell trajectory is imposed here. The [Kovacs comparison](SOURCES.md) motivates matching visible data before comparing the future.

## Preparation

Use local conformal time $\eta$ with $d\eta=dt/c$ along the material, $f=dG/d\eta$, rate $\Lambda=100$, quiet initial oscillators and preparation duration $L=3$. Define the compact template on $0\le y\le L$ by
$$
 \theta=\pi y/6,\qquad
 h(y)=16\sin^6\theta\,\cos^7\theta\,(7-15\sin^2\theta).
$$
Extend $h$ by zero. Its derivatives through order five vanish at both endpoints. For $0\le s\le L$ prescribe
$$
 f_\pm(s)=\pm a\,[h(L-s)-h''(L-s)/\Lambda^2],\qquad a>0,
$$
then set both drives to zero. Here $a$ is a drive scale, unrelated to the wall radius. The cosine expansion $h=\sum_{j=0}^7 b_j\cos[(2j+1)\theta]$ has
$$
 1024\,b=(35,105,-105,-147,63,77,-13,-15).
$$
Thus $\sum b_j=\sum(-1)^j b_j/(2j+1)=0$. In particular $\int h\,dy=\int f_\pm\,ds=0$. Both $G$ and its first derivative agree between the two preparations at the end. Each oscillator pair changes sign between the two histories, so their energies coincide at every time. For the same material labels and density, this also agrees in the reservoir contribution to pressure. These histories can be specified on a branch with $G_\phi>0$ by taking $a$ sufficiently small. Their realization would require control of the scalar drive.

## Readout and delayed return

Use one [spectral group](../../checkpoint_2026_12_14/net/SPECTRA.md) with unit fraction, $\Omega_n=(2n+1)\pi/T$ and $w_n=4\Lambda^2/[T(\Omega_n^2+\Lambda^2)]$. Write $z_N(\tau)=Z_+(L+\tau)/a$, where $Z$ is the response in the oscillator force $-c^{-4}G_\phi Z$. Changing the preparation sign negates $z_N$. Integrating twice by parts gives
$$
 z_N(\tau)=\frac4T\sum_{n=0}^{N-1}\int_0^L h(y)\cos[\Omega_n(y+\tau)]\,dy,\qquad \tau\ge0 .
$$
The factor $1+\Omega_n^2/\Lambda^2$ from the drive cancels the denominator of the Lorentzian weights.

For $T=6$ the odd cosines are orthogonal on $[0,3]$ with squared norm $T/4$. Hence $z_N(0)=\sum b_j=0$ exactly for every $N\ge8$. The real part of each retained low Fourier integral is $T b_j/4$ before the drive factor, so at least one oscillator is excited. The energy $E_b=\frac12\sum_n w_n|\int_0^L f(s)e^{-i\Omega_n s}ds|^2$ is positive. With 16,384 modes its computed value is about $0.0790300\,a^2$.

For any $T$ in the allowed range, taking the infinite sum uses the [alternating image kernel](../../checkpoint_2026_12_13/bath/SPECTRUM.md). Equivalently, $(1-\Lambda^{-2}\partial_y^2)\Lambda e^{-\Lambda|y|}=2\delta(y)$ distributionally. Thus
$$
 z_\infty(\tau)=2\sum_{m\in\mathbb Z}(-1)^m h(mT-\tau).
$$
The exponential comparison has only $m=0$, giving zero throughout $\tau\ge0$. The discrete spectrum first contributes $-2h(T-\tau)$ for $T-L\le\tau\le T$. At $T=6$ this predicts
$$
 z_\infty(5)=-351\sqrt3/1024,\qquad z_\infty'(5)=477\pi/2048.
$$
This derivative tests a clock variation applied after preparation. For example, rescaling the later clock to $(1+\epsilon)\tau$ changes the response at fixed $\tau=5$ with derivative $5z_N'(5)$. No work flows when $f=0$, even though the response changes.

## A bound for the entire finite family

Put $B=\sum |b_j|(2j+1)^6=26406905/64$. Six integrations by parts give
$$
 \left|\int_0^L h(y)e^{i\Omega_n y}\,dy\right|
 \le\frac{3B(T/6)^6}{(2n+1)^6}.
$$
For $p>1$, midpoint convexity gives $\sum_{n\ge N}(2n+1)^{-p}\le [2^p(p-1)N^{p-1}]^{-1}$. For $5.994\le T\le6.006$ and $N\ge16384$ this yields uniform, unshifted estimates
$$
 |z_N-z_\infty| \le \frac{12B(T/6)^6}{320\,T\,N^5}<2.3\times10^{-18},\qquad
 |z_N'-z_\infty'|\le\frac{12\pi B(T/6)^6}{128\,T^2\,N^4}<4.8\times10^{-14}.
$$
These are truncation bounds in exact arithmetic. Ordinary double precision cannot resolve the first bound in the response.

The cosine expansion gives $\|h'\|_\infty<1.9$ and $\|f_\pm/a\|_1<1.65$. The unperturbed weight sum is below 101. For independent frequency changes of at most $10^{-8}$ and relative changes of the squared couplings of at most $10^{-8}$, the absolute response error from these changes is bounded by
$$
 101(1.65)10^{-8}(1+L+\tau).
$$
This follows by first changing the frequency in each cosine and then its weight. All groups are silent in the infinite image calculation up to $\tau=2.994$. At $\tau=5$, the same image has the same sign in every group, with change from the $T=6$ value at most $2(1.9)(0.006)$. Averaging over any allowed positive mixture preserves the bounds. For the normalized positive-preparation response with the errors included,
$$
 \boxed{|z(\tau)|<0.000012\quad (0\le\tau\le2.994),\qquad z(5)<-0.57 .}
$$
Exact initial cancellation was proved for the single unshifted group at $T=6$. Only near-cancellation is required for the mixture estimate. The same family also satisfies $z'(5)>0.63$. Write $F(y)=f_+(L-y)/a$. Integrate the clock derivative by parts, replacing $F$ by $-F'$ in the original weighted cosine response. The endpoints vanish. This avoids estimating the sum of frequency times weight, which grows with the cutoff. With $\|F'\|_1<5.71$ the detuning cost is below $101(5.71)10^{-8}(1+3+5)$. The image derivative changes by at most $2(8.26)(0.006)$ across the allowed periods, since $\|h''\|_\infty<8.26$. Subtracting both costs and the slope truncation error from $477\pi/2048$ gives the stated bound.

## Independent energy check

For a group without detuning let $H_n=\int_0^L h(y)e^{i\Omega_n y}dy$. Expand the zero extension of $h$ on $[0,T]$ in the full half-integer Fourier basis. It is the ordinary Fourier basis times a common phase $e^{i\pi y/T}$. The coefficients at opposite frequencies are conjugate and the endpoint values vanish. Parseval for $h$ and $h'$ gives
$$
 \frac{E_\infty}{a^2}
 =\frac2T\sum_{n\ge0}(1+\Omega_n^2/\Lambda^2)|H_n|^2
 =\int_0^L (h^2+h'^2/\Lambda^2)\,dy
 =\frac{20691}{262144}+\frac{851\pi^2}{83886080}.
$$
For the last step use the eight cosines and the orthogonality of their sine derivatives on $[0,3]$. Applying the bound on $H_n$ with the tail estimates for $p=12,10$ gives $0\le(E_\infty-E_N)/a^2<1.9\times10^{-35}$ over the stated range of $T,N$ before individual perturbations.

The [checker](check_hidden.py) tests the polynomial and constants exactly and evaluates a separate finite sum of oscillator transforms at two resolutions.

## A clock error that a force check can miss

For this prescribed drive, the integrating-factor Runge–Kutta rule in [the solver](memory.py) reduces to Simpson quadrature in the variable $y=L-s$ with the oscillator phase inside the integrand. Let $M$ be the number of uniform preparation panels of width $\Delta=3/M$. For each complex exponential in the drive use $\nu=\Omega_n\pm(2j+1)\pi/6$. Its numerical integral is exactly the following expression in real arithmetic,
$$
 \frac{\Delta}{6}\left(1+4e^{i\nu\Delta/2}+e^{i\nu\Delta}\right)
 \sum_{r=0}^{M-1}e^{i\nu r\Delta}.
$$
At $\nu\Delta=2\pi$ the exact integral vanishes while this expression equals $-L/3$. The phase advance during a panel can be exact and still give a spurious response through sampling. For $M=8000$ and $N=16384$ the retained frequencies include such pairs, since $2n+1\pm(2j+1)=4M$ is possible.

With unit drive scale, evaluate the full sum over all 16,384 modes at $T=6$, then rotate freely to $\tau=5$. The checker uses the solver's spectrum and half and full phase factors, sums the geometric progression analytically and compares to the separate transform above. For $M=8000$, the absolute errors in energy, $z_N(0)$, $z_N(5)$ and $z_N'(5)$ are approximately $6.26\times10^{-7}$, below $10^{-12}$, $7.06\times10^{-6}$ and **0.205** respectively. Thus even an excellent cancellation at the start can miss a substantial later clock error. For $M=18750$ and $37500$ all four differences are below $10^{-11}$. These smaller steps exclude the displayed resonance for this drive. The test omits roundoff from repeated stepping and says nothing quantitative about convergence for the evolving shell.
