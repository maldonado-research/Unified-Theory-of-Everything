# Resolving the small transmitted difference

The transmitted difference closest to zero in [the table](shear.csv) is about $-1.82\times10^{-15}$. Its two individual amplitudes are close to one. The dedicated `deltaT` column matters here. At mass 1 and $s=8192$, subtracting the printed decimal amplitudes gives $-1.7\times10^{-15}$. Propagating the difference directly gives $-1.8161244\times10^{-15}$.

[Run the independent check](check_grid.py) with `python -B check_grid.py` in this directory. It uses NumPy and the CSV, with no call to [the adaptive solver](shear.py).

## Radial grid and matrix exponential

Divide $[4.67,4.69]$ into equal radial cells. Use the same mass function $M$ and $F=1+r^2-M/r^2$. Compute the lapse independently from

$$
 g=(\log N)'=(r+M/r^3)/F,\qquad
 N(r)=\sqrt{F(4.69)}\exp\left[-\int_r^{4.69}g(v)\,dv\right].
$$

Use four-point Gauss–Legendre integration on half cells to reach every midpoint. The optical width of each cell is $h=\Delta r/(N\sqrt F)$. For $u=rg$, $\rho=3M'/(2r^3)$ use

$$
 \kappa^2=N^2 F\left[g'+(3u-2u^2)/r^2\right],\qquad
 V=N^2\left[\frac{8+3F/4}{r^2}+\frac{3}{2r}(Fg+F'/2)+2\rho u/3\right].
$$

These are the fixed-angular-momentum radial frequency and the geometric wave potential with the common pressure term. Freeze all coefficients at the midpoint. In each [tensor channel](CONTEXT.md) put $A=c_T N^2\rho u^2$, $b=N\sqrt F(7/2-2u)/r$ and

$$
 J=\frac{A}{s^2+\kappa^2-A},\qquad
 d=\frac{V-J(\kappa^2+b^2-A)}{2s},\quad
 p=d+(b-s)J,\qquad q=-d+(b+s)J .
$$

In terms of wave and reduced flux $(W,Z/s)$ form the traveling amplitudes $(I,O)=\tfrac12(W-Z/s,W+Z/s)$. Their generator in the **inward** optical direction satisfies

$$
 B=\begin{pmatrix}s+d&p\\q&-s-d\end{pmatrix},\qquad
 B^2=\lambda^2\mathbf 1,\qquad
 \lambda^2=s^2+V+J(V-\kappa^2-b^2).
$$

Start at $(1,0)$ on the outer edge. Remove the vacuum growth in each step using the exact constant-coefficient map

$$
 P=e^{-sh}\left[\cosh(\lambda h)\mathbf 1+
 h\,\frac{\sinh(\lambda h)}{\lambda h}B\right].
$$

The check verifies $\det P=e^{-2sh}$ in every cell. At the inner edge $R=O/I$ and the delay-corrected transmission is $T=1/I$. Both front integrals use the same grid. The exponential weight in the reflection integral is integrated exactly in each optical cell.

## Avoiding the loss of the difference

Write $P_{11}=1+C$, $P_{12}=U$ and $L=e^{-sh}\sinh(\lambda h)/\lambda$. The script evaluates

$$
 C=\operatorname{expm1}\left(\frac{(\lambda^2-s^2)h}{\lambda+s}\right)
 -\frac{Lpq}{s+d+\lambda}
$$

with $\lambda^2-s^2$ taken directly from the formula above. It accumulates $I-1$ and separately updates $D=I_1-I_0$ by

$$
 D_{\rm new}=(1+C_1)D+(C_1-C_0)I_0+U_1 O_1-U_0 O_0 .
$$

The exponential difference within $C_1-C_0$ uses $e^{x_1}-e^{x_0}=e^{x_0}\operatorname{expm1}(x_1-x_0)$ and $x_1-x_0=h(J_1-J_0)(V-\kappa^2-b^2)/(\lambda_1+\lambda_0)$. Then $\Delta T=D/(I_0 I_1)$. This procedure checks the adaptive solver's logarithmic calculation using the linear transfer matrices.

## Convergence across all 33 rows

Let $Y_n$ be the midpoint result on $n$ cells. Extrapolate each quantity by $E_n=Y_n+(Y_n-Y_{n/2})/3$ before forming the ratios. The following values used NumPy extended precision with a 64-bit significand.

| Cells $n$ | Maximum change in any $R$ from $n/2$ | Extrapolated $\Delta T/T_{\rm front}$ at mass 1, $s=8192$ |
|---:|---:|---:|
| 1024 | $1.401\times10^{-12}$ | 0.681100096736 |
| 2048 | $3.502\times10^{-13}$ | 0.681100096371 |
| 4096 | $8.755\times10^{-14}$ | 0.681100096349 |
| 8192 | $2.189\times10^{-14}$ | 0.681100096347 |

| Mass | $s$ | $\Delta R/R_{\rm front}$ | $\Delta T/T_{\rm front}$ |
|---:|---:|---:|---:|
| 1 | 8192 | 1.000944379 | 0.681100096 |
| 4 | 8192 | 1.000940127 | 1.008533001 |
| 7 | 256 | 1.028359765 | 1.368898494 |
| 7 | 8192 | 1.000935883 | 1.001560061 |

The largest absolute changes in these two ratios over the entire table from $E_{4096}$ to $E_{8192}$ were $1.5\times10^{-14}$ and $2.4\times10^{-12}$, rounded up. Against the dedicated CSV columns the largest ratio gaps were below $1.4\times10^{-13}$ and $3.6\times10^{-13}$. Individual $R,T$ values agreed within $7.2\times10^{-16}$ and $1.3\times10^{-14}$ respectively. The transmission gap for a single channel can exceed the signal of interest. Only the separate difference calculations support the ratio test.

These are measured discrepancies in two numerical methods for the same equations. They provide no rigorous error enclosure and do not bound the error of a front approximation at other masses or frequencies.
