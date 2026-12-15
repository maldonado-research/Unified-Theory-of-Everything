# Preparing the first three force moments with nonzero energy

The [displacement bound](DISPLACEMENT.md) excludes a quiet oscillator record at $\phi=0.006$ after the specified quiet start. But the low-order expansion in the [marker calculation](MARKER.md) needs far less than the entire record. For the unshifted $T=6$, $N=16384$ spectrum there are **prescribed** drives from $\phi=0$ and quiet oscillators preparing $\phi=0.006$, $u=0.001$ and
$$
 Z=\sum\lambda_j Y_j=0,\qquad
 \sum\lambda_j\omega_j\pi_j=0,\qquad
 \sum\lambda_j\omega_j^2Y_j=0.
$$
This is a preparation of the local material response. It requires an imposed scalar history including frequencies above the oscillator cutoff. No gravitational solution is supplied during that interval.

## Why three moments matter

After release the old pairs contribute $\sum\lambda_j[Y_j\cos(\omega_j y)-\pi_j\sin(\omega_j y)]$ to $Z$ at elapsed conformal time $y$. This term and its first two derivatives vanish initially. The newly driven part has the same kernel as in the quiet problem. If $R,n$ agree at release, choose the constant residual label $Q=c^4R-E$ with $c=n^{-1/3}$. Then $c$ evolves by the same count law, and the [local equations](LOCAL.md) give the same material force and its first two proper derivatives as for quiet initial pairs. These identities hold as spatial functions.

In particular the scalar velocity agrees through order three in time, and the stress also agrees through order three. The expansion through order four uses this stress through order three and the projected Euler equation. With initially uniform field and velocity, normal flow and zero initial acceleration, the projected field gradient vanishes initially, so a difference of order three in the force contributes to the Euler equation only from order four on. The material density equation gives its first possible difference at order four. Thus the fluid velocity first differs at order five or higher. Its effect on the time component of the four-velocity begins even later by normalization. The expansion through order four is preserved, including for smooth parameter variations. Higher coefficients, actual turning times and the numerical series need not coincide. Any tuning by the implicit function theorem must be applied to the new analytic family.

## Seven trigonometric terms

Use backward conformal lag $s\in[0,3]$ from release. Fix $.99\le c\le1.01$ and $|H|\le0.01$ at release. For example prescribe the earlier clock as $c(s)=c\exp(-cHs)$, matching $\mathcal D c=cH$ there. With $p=\pi/6$, $\omega_j=(2j+1)p$, $k_j=1+\omega_j^2/10000$, $w_j=\lambda_j^2=2/(3k_j)$, write $C_j=\cos(\omega_j s)$ and $\nu=8Np$. Use
$$
 f(s)=aL(s)+b C_0+d C_{100}+x C_N+y C_{2N}+z\sin(\nu s),
 \qquad L=2k_0C_0-3k_1 C_1+k_2 C_2 .
$$
Here $d$ denotes a coefficient only. Set $G(\phi(s))=\int_s^3 f(t)\,dt$, so $f=c(s)g(\phi)u$. All terms vanish at $s=3$. At release put $v=-V'(0.006)$ and choose
$$
 z=-\sqrt8\, c^2(v-2Hu)/\nu .
$$
This enforces $f'(0)=-\sqrt8\,c^2(\mathcal D u+Hu)$ for the free endpoint equation $\mathcal D u=v-3Hu$. In particular $|z|<4\times10^{-7}$. The remaining conditions are
$$
 f(0)=A=\sqrt8\,c u,\qquad
 \int_0^3 f=I=0.0012+\tfrac{2}{21}(8^{3/2}-1)0.00003+\sqrt8(0.006-0.00123)
$$
and the three moments. The integral uses the linear variation of $g^2$ on the shoulder.

For the cosine projections use orthogonality, $\int C_j C_n=(3/2)\delta_{jn}$. The low combination $L$ has coefficient sum zero and sum after division by $k_j$ zero. The same projections of the two high cosines vanish on retained modes. The sine has projections $l_n=\nu/(\nu^2-\omega_n^2)>0$. Therefore the first and third moments are both zero when
$$
 b+d=-\tfrac23 z\sum_{n<N}l_n,\qquad b/k_0+d/k_{100}=-\tfrac23 z\sum_{n<N}l_n/k_n .
$$
Indeed $w_n k_n=2/3$. We have $\sum l_n<0.26$, $1/k_0-1/k_{100}>0.52$, so $|b|,|d|<3\times10^{-7}$.

Write $M(P)=\sum_{n<N}w_n\omega_n\int_0^3 P(s)\sin(\omega_ns)\,ds$. Product to sum gives
$$
 M(C_j)=\sum_{n<N}\frac{w_n\omega_n}{\omega_n+(-1)^{n+j}\omega_j},\qquad
 M(\sin\nu s)=\sum_{n<N}(-1)^{n+1}w_n\omega_n l_n .
$$
The [rational sums](check_moments.py) give $|M(L)|<0.001$, $|M(C_0)|,|M(C_{100})|<101$, $|M(\sin\nu s)|<1$, $-2.17<M(C_N)<-2.16$ and $-0.102<M(C_{2N})<-0.1$. Use
$$
 x+y=A-b-d,\quad M(f)=0,\quad \int_0^3 f=I .
$$
Eliminating $y$ then $x$, the slope of $x$ with respect to $a$ has magnitude below $0.0005$. For $0.0023\le a\le0.0025$ one has $|x|<0.0002$ and $|y|<0.0031$. The integral of $L$ lies between 6.10 and 6.12 and $\int C_j=(-1)^j/\omega_j$. The total integral increases strictly with $a$ and brackets $I$ on the stated interval. This proves existence and uniqueness using exact real coefficients. All coefficients depend analytically on $c,H$.

## Energy, earlier history and release

By orthogonality of the cosines and the triangle inequality for the sine, $\|f\|_2^2<0.00015$ and $\int|f|<0.022$. The signed odd frequencies are orthogonal on a length-six interval. Extend by zero and apply Bessel's inequality to obtain $\sum_{n<N}|\int_0^3 f e^{i\omega_ns}|^2\le3\|f\|_2^2$. Thus $E\le\|f\|_2^2$, since $w_n\le2/3$. At $R=0.00037$ this leaves $Q>0.00020$. The energy is positive by the displacement bound. The canonical pairs and $Q$ at release depend analytically on the initial spatial data. In the round marker construction these depend on a single polar variable. Hence the initial spatial canonical one-form is an exact gradient, with the same current-potential construction as for [the local equations](LOCAL.md).

One may also realize the residual energy using the [guarded stores](LABELS.md) during preparation. Start with $X=0.162$ and trigger label $d=0.000003$ so its gate is already saturated. The low combination without the $k_j-1$ corrections is $16\sin^4(ps)\cos(ps)$. Its integrated contribution to $G$ is $16a(1-\sin^5(ps))/(5p)$. The other integrated contributions, including those corrections, have total magnitude below $0.000016$ at every lag by $|\int_s^3 C_j|\le2/\omega_j$. Thus $\phi\ge-0.000016$ throughout and $\phi>W$ for $s\le2.9$, where $W=0.00004$. In the first 0.1 conformal units, lasting at most 0.105 proper units, the saturated integrated impulse is between $-0.0008$ and 0.162. The same averaging argument as in the label bound gives $|X|\le0.1628$ throughout and $|X|\le0.01(0.105)(0.1628)$ at lag 2.9 because the impulse has reached 0.162. Consequently $X^2/2+d<0.000032$ there and remains constant afterward. Choose the earlier advected $r_0$ to supply the remaining positive $Q$ at release. This is a different initial store and radiation preparation from the original pulse. The earlier scalar path is not required to obey the free scalar equation. Only the reduced post-shoulder data, with $Q$ in place of separate labels, are used for the analytic free extension.

See the [direct nonquiet continuation](PREPARED.md) for a numerical test on the single-pattern geometry.
