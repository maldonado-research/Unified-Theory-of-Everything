# The orbit frequencies seen by the scalar field

**At one radius the collisionless response has two independent coupling directions at each positive orbit frequency of the degree up to $\ell$, and just one at $\ell+2$.** That last coupling vanishes on a particular regular vacuum mode at exactly the same frequency. The distinction matters when translating a material response into a gravitational signal.

Take $\ell\ge2$, $r>0$, $f=1+r^2$, $x=\arctan r$, $k=\ell(\ell+2)$, $m=k-3$ and $q=s^2$. Keep the incident vacuum field data $(X,P)=(\Phi,\Phi_x)$ and the test data $(Y,Q)=(y,y_x)$ independent at this radius. The results are for the local bilinear response per unit mass, before solving the propagation and boundary problem. In this note $Y$ denotes the test master value.

## Summing the orbits

Use the [metric pairing](RECIPROCITY.md) with the normalization of [kinetic.py](kinetic.py). Write $(a,b,c,d)=r^{3/2}(h,h_{p_r},h_r,h_L)$ for the four incident particle Hamiltonian amplitudes. Use subscript $t$ for test amplitudes, including the reversal $s\mapsto-s$ in the shift. Define
$$
 A=a/(2r),\quad A_t=a_t/(2r),\quad
 \beta=b-sA,\quad \beta_t=b_t+sA_t,\qquad
 E=d+c/(2r),\quad E_t=d_t+c_t/(2r).
$$
Here $A$ is a shorthand for the Hamiltonian combination. Put
$$
\begin{aligned}
 e&=E_t a+a_t E+2a_t a/r^2,\\
 \gamma_2&=c_t A+A_t c+4A_t A/f,\\
 \gamma_1&=c_t\beta-\beta_t c-4(\beta_t A-A_t\beta)/f,\\
 \gamma_0&=-f c_t c-4\beta_t\beta/f .
\end{aligned}
$$
Let $\mathcal K$ denote the uniform mean of the stream motion term called `kinetic` in the code. The corresponding part of the shell response is $9\mathcal K/(km r^3)$. For $n=-\ell,-\ell+2,\ldots,\ell$, $z=s+in$, the two forces $b+inA$ and $b_t-inA_t$ become $\beta+zA$ and $\beta_t-zA_t$. Substituting the orbit solution then gives
$$
 -f\mathcal K=\left\langle
 \frac{\gamma_2 z^2+\gamma_1 z+\gamma_0}{z^2+4}
 -\frac{in}z e\right\rangle .
$$
Write $G=\langle1/z\rangle$. Partial fractions shift the index by exactly one step in either direction. Specifically, $z/(z^2+4)$ is the half sum of $1/(z-2i)$ and $1/(z+2i)$ and $1/(z^2+4)$ is their difference divided by $4i$. The overlapping terms give
$$
\begin{aligned}
 U&=\left\langle\frac{z}{z^2+4}\right\rangle
 =G+\frac{s}{\ell+1}\left(\frac1{q+(\ell+2)^2}-\frac1{q+\ell^2}\right),\\
 W&=\left\langle\frac1{z^2+4}\right\rangle
 =\frac1{2(\ell+1)}\left(\frac\ell{q+\ell^2}+\frac{\ell+2}{q+(\ell+2)^2}\right),\\
 -f\mathcal K&=\gamma_2+\gamma_1 U+(\gamma_0-4\gamma_2)W-(1-sG)e .
\end{aligned}
$$
Only $G$ requires a sum. In $sG$ every positive $j$ in the degree list contributes $2q/[(\ell+1)(q+j^2)]$. The zero index for even $\ell$ contributes $1/(\ell+1)$. The shift is odd in $s$ and the other metric terms are polynomials in $q$. Consequently $\gamma_1/s$ is polynomial in $q$ and the complete mean is rational in $q$ with no pole at zero.

## Signs and ranks

For a bilinear expression $F$ write $[F]$ for the matrix in $(X,P) [F] (Y,Q)^T$. Define
$$
 D=\gamma_1/s+e,\qquad L=\gamma_0-4\gamma_2.
$$
Set $k=\ell(\ell+2)$. For every $0<j\le\ell+2$ of the degree parity, the coefficient of $1/(q+j^2)$ in $9\mathcal K/(km r^3)$ is $9M_j/[km r^3 f(\ell+1)]$, where the following matrices are evaluated at $s=ij$,
$$
\begin{aligned}
 M_j&=2j^2[D] &&(j<\ell),\\
 M_\ell&=[-2qD+s\gamma_1-\ell L/2],\\
 M_{\ell+2}&=[-s\gamma_1-(\ell+2)L/2] .
\end{aligned}
$$
These signs refer to the coefficient in $q$, prior to changing variables to $s$. All are real symmetric. For $j<\ell$ set $g=k-(j+2)(j+4)\ge0$. The following [exact polynomial checks](check_sum.py) use the metric reconstruction, expand in the indicated variables and verify every nonzero coefficient is positive.

| Polynomial | Variables | Terms | Constant |
|---|---|---:|---:|
| $3f[D]_{22}/r^2$ | $r,j,g$ | 8 | 46 |
| $9f^2\det[D]/r^2$ | $r,j,g$ | 54 | 700 |
| $18f(M_\ell)_{22}/\ell$ | $r,\ell$ | 11 | 36 |
| $27f^2\det M_\ell/[4\ell^5(\ell-1)^2]$ | $r,\ell$ | 15 | 36 |

A positive diagonal entry and a positive determinant prove positive definiteness through $j=\ell$. At the upper frequency put $p_*=(2\ell+3-r^2)/(2r)$. Direct factorization gives
$$
 (X,P)M_{\ell+2}(Y,Q)^T
 =\frac{\ell^2(\ell-1)^2(\ell+2)}{18 f}
 (P-p_*X)(Q-p_*Y).
$$
This matrix is positive semidefinite of rank one. Thus all the listed poles occur when both vacuum data pairs can be chosen freely. The contact terms are polynomials in $q$. The soft comparison has a separate denominator
$q(q-1-4r^2-k/3)-k(1+4r^2/3)$.
At $q=-j^2$ this is $j^4+j^2-k+j^2k/3+4r^2(j^2-k/3)$, positive for $j\ge\ell\ge2$. Possible coincidences at lower frequencies require care when subtracting the soft response.

### How many oscillators would reproduce this response?

Remove the polynomial part of the stream matrix by division. For this strictly proper rational part, consider representations by independent scalar coordinates satisfying $(\partial_T^2+j^2)u=\text{linear input}$ with zero past and a linear readout. Each coordinate supplies at most one rank at its pole. Conversely every positive matrix above splits into as many real outer products as its rank. Driving and reading each coordinate with the same corresponding vector realizes the matrix. The minimum count for the two independent local field inputs and outputs is therefore
$$
 2\lceil\ell/2\rceil+1
 =\begin{cases}\ell+1&\ell\text{ even},\\ \ell+2&\ell\text{ odd}.\end{cases}
$$
This counts the memory of the local linear transfer in this oscillator class. It does not count independent observations, fields in a covariant material action, or the modes of a self-gravitating cloud.

## A cancellation in the projection

For $u_*(x)=(\sin x)^{\ell+3/2}\sqrt{\cos x}$ one has
$$
 \frac{u_{*,x}}{u_*}=p_*,\qquad
 \partial_x p_*+p_*^2=V-(\ell+2)^2,\qquad
 V=\frac f{r^2}(k+3/4-r^2/4).
$$
Thus $u_*$ is a vacuum solution regular at the center at the upper frequency. The other local center exponent is $-\ell-1/2$. A regular center solution at this frequency annihilates the upper pole coefficient at every layer, whether used as incident field or test. For data analytic in $q$ there, a single such projection removes the simple material pole. A singular propagation factor, for example a vanishing Green function Wronskian, needs separate treatment. An arbitrary continuation of the direct signal outside a finite strip need not select the center-regular mode. This is why a pole count at one layer alone cannot predict the measured frequency spectrum.
