# The pulse reaches the shell for every donor angle

We bound the [specified homogeneous launch](../wave_capture/NUMERICS.md) through the end of the direct pulse. Use the listed decimal inputs as exact model constants. Allow **any** real angle $\alpha$ with initial donor position vector $(\cos\alpha,\sin\alpha)$ and initially zero mode velocities. All wall variables other than radius and expansion start at zero at first light.

Let $s$ be donor proper time, $t$ elapsed wall proper time from first light, and $T$ the wall duration. Write $m$ for the donor rest energy to distinguish it from the wall memory. Let $e$ be total wall energy density, $p$ material pressure and $K=r+p$. The estimates use only the homogeneous energy identities, nonnegative potential and the material bound $0\le K\le 2r$. The [storage restriction](../compression/RESPONSE.md) supplies the pressure bound for the driven law when the free remainder is nonnegative.

Throughout illumination,

$$
\begin{gathered}
4.68<R<4.698564<4.699<a\le 4.7,\qquad
9.2<\mu\le22.09,\qquad B_s>4.18,\\
T<0.01,\qquad \int_0^T j^2\,dt<0.0135,\qquad
0\le e<0.016,\qquad -0.017<H<0 .
\end{gathered}
$$

The gap separates the donor at emission from the receiver at the corresponding arrival in the specified radial ray model. No assumption about the donor after the last emitted ray is made. The bounds below use [rational arithmetic](check_geometry.py) for all constant comparisons.

## Bounding the outward motion

Set $w=(X,v)^T$, $z=w^Tw$ and write $w'=Lw$ for the two-mode system, where
$$
L=\begin{pmatrix}0&\Omega\\-\Omega&-GG^T/2\end{pmatrix}.
$$
Then $z'=-(G^Tv)^2$ and $m=E_0(1+z)/2$ lies between $E_0/2$ and $E_0$. A bound on the *integral* of $z$ controls the largest possible outward excursion. Solve
$$
L^T P+P L=-I.
$$
The checker solves the ten linear equations of this symmetric system and verifies $P>0$ and $0.00102 I_2-P_{XX}>0$ by leading principal minors. Thus for every prefix,
$$
\int_0^s z(\sigma)\,d\sigma=w(0)^TPw(0)-w(s)^TPw(s)<0.00102.
$$

Write $l=\exp\lambda$, $b=l(1+z)/2$ and $d_R=\sqrt{1+R^2}$. Then $\beta_R=d_R(b+1/b)/2$, $R'=d_R(b-1/b)/2$. Initially $1.82<l<1.824$ by the outward root of the mass equation. Provisionally assume $4.68\le R\le4.71$ and $1.79\le l\le1.824$. Then $4.78<d_R<4.82$, $0.895\le b\le1.824$ and $\beta_R<5.8$. The donor equations give
$$
-1.3<\lambda'=-R\beta_R/(1+R^2)-2m/R^3<0 .
$$
The donor duration $4\pi/\omega$ is below $0.00832$, so $l>1.82(1-1.3\times0.00832)>1.79$. Also $R'>-0.54$, which keeps $R>4.68$.

For the upper bound use $b\le k(1+z)$ with $k=1.824/2$. If $b\le1$ the motion is inward or stationary. Otherwise monotonicity in $b$ and
$$
4.82[k^2(1+z)^2-1]-6.4zk(1+z)<0
$$
give $R'<3.2 z$. The displayed quadratic has negative leading coefficient and negative discriminant. Consequently $R<4.6953+3.2(0.00102)=4.698564$ for every prefix. These strict bounds preclude a first exit.

Now $B_s=d_R b-2m/R^2>4.18$ and $\mu=4m(\beta_R-m/R^2)>9.2$. Differentiating gives $\beta_R'=R'(m'/m-2m/R^3)$ and
$$
\mu'=4m'B_s=-2 E_0 (G^Tv)^2 B_s\le 0.
$$
In particular $\mu\le\mu_0=22.09$ and $1+R^2-\mu/R^2>0$.

## Bounding the receiving wall

The [initial arrival calculation](../wave_capture/simulate.py) uses a radial delay
$$
\int_{R_0}^{4.7}\frac{dr}{1+r^2-\mu_0/r^2}
=\int_0^{\tau_*}\frac{\sqrt{\mu_0-s^2}}{\mu_0-s^2-s}\,ds .
$$
The left side is at most $(4.7-R_0)/(1+R_0^2-\mu_0/R_0^2)$. The right integrand is at least $1/4.7$ on $[0,0.0011]$, giving $0<\tau_*<0.0011$. Thus $a(0)=\sqrt{\mu_0-\tau_*^2}>4.699999$ and $-0.00005<H(0)=-\tau_*/a(0)^2<0$.

Provisionally take $4.699\le a\le4.701$, $|H|\le0.017$, $e\le0.016$. The state constraint gives $e\ge0$. The clock and mass identities imply
$$
\frac{dt}{ds}=\frac{a(1+e+H)}{B_s},\qquad
\dot\mu=-2a^4(1+e+H)j^2.
$$
Therefore for any prefix in this box
$$
t<\frac{0.00832(4.701)(1.033)}{4.18}<0.01,\qquad
I(t)=\int_0^t j^2\,dt<\frac{22.09-9.2}{2(4.699)^4(1-0.017)}<0.0135 .
$$

Since $0\le u^2+K\le 2e$, integration of $\dot e=j^2-3H(u^2+K)$ gives $e\le I(t)+6(0.017)(0.016)t<0.016$. Using the acceleration equation
$$
\dot H=a^{-2}-2\mu a^{-4}-3(1+e)(u^2+K)-j^2
$$
gives
$$
H>-0.00005-I(t)-0.01[2(22.09)/(4.699)^4+6(1.016)(0.016)]>-0.017,
\qquad
H<0.00046-I(t).
$$
Also $|a-a(0)|\le4.701(0.017)t$ keeps $a$ strictly inside the proposed range. This closes the bounds without assuming contraction. All remaining material variables stay finite there. In particular $|\phi|\le t\sqrt{2(0.016)}<0.00179$ and the adjustment at $\phi=0.08$ never acts during the pulse. The linear memory equations have bounded coefficients and integrable input. The conformal duration is less than $0.01/4.699$.

While $\mu\ge11.1$, monotonicity of the mass and $2\mu>a^2$ give $\dot H<0$. At any time when $\mu<11.1$ the lost mass gives
$$
I(t)>\frac{22.09-11.1}{2(4.701)^4(1.033)}>0.010.
$$
Hence $H<0$ throughout and $a\le4.7$. This excludes an expansion during illumination independently of the later evolution. These estimates apply to the specified homogeneous effective equations. They do not enclose bulk perturbations or establish an observation.
