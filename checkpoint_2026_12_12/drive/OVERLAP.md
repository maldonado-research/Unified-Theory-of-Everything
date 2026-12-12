# Why so little of the drive remains in the first response coordinate

The [energy bound](BOUND.md) limits the total energy that can support expansion. This separate test asks how much of a signed incident pulse reaches the first response coordinate directly. It uses the [matched drive](MODEL.md), starts at vacuum and ends at the prescribed cutoff. **For the 17 test pulses, very little response time accumulates. There is no cancellation between positive and negative parts of the incident wave.**

## Two factors on the realized trajectory

Use wall time $t\in[0,T]$. Write $X=a^2x_1$, $J=a^2j$ and $L_1=C\theta+bu$. Here $C$ is the first component of $h$. The first equation for the internal coordinates becomes

$$
\dot X+f^2 X=a^2 f L_1-2 fJ .
$$

Define $\tau(t)=\int_0^t f^2\,dt'$ and $k(t)=f(t)\exp[\tau(t)-\tau(T)]$. Starting at $X=0$ gives

$$
X(T)=X_j+X_{\rm other},\qquad
X_j=-2\int_0^T kJ\,dt,\qquad
X_{\rm other}=\int_0^T ka^2 L_1\,dt .
$$

The comoving incident integral is $E_J=\int_0^T J^2dt$. For nonzero $E_J$ and $\tau(T)$,

$$
\frac{X_j^2}{2E_J}
=\underbrace{\left(1-e^{-2\tau(T)}\right)}_{\text{response time factor}}
\underbrace{\frac{\left(\int_0^T kJ\,dt\right)^2}
{E_J\int_0^T k^2dt}}_{\text{squared overlap}} .
$$

Indeed $2k^2$ is the derivative of $\exp[2\tau(t)-2\tau(T)]$. The second factor lies between zero and one by Cauchy–Schwarz. At fixed kernel, equality requires $J$ proportional to $k$. A changed incident wave also changes the material and geometry, so this algebra does not prescribe an optimal physical source. The two terms in $X(T)$ are amplitudes and their energies do not add. The actual first-coordinate fraction is $X(T)^2/(2E_J)$.

## Numerical results

| Launch | Response time factor | Squared overlap | Direct fraction | Actual first-coordinate fraction |
|---|---:|---:|---:|---:|
| Center | 1.71103 × 10⁻⁶ | 0.33104 | 5.66422 × 10⁻⁷ | 5.66430 × 10⁻⁷ |
| Offset | 1.67966 × 10⁻⁶ | 0.35882 | 6.02699 × 10⁻⁷ | 6.02708 × 10⁻⁷ |

Across the [17 runs](OVERLAP.json), $\tau(T)$ ranged from $8.2885\times10^{-7}$ to $8.8723\times10^{-7}$. The first factor was below $1.78\times10^{-6}$. Squared overlap ranged from about 0.308 to 0.403. The direct fraction was between $5.44\times10^{-7}$ and $6.69\times10^{-7}$. In each case $0<X_{\rm other}/X_j<8\times10^{-6}$. The [calculation](overlap.py) integrates both terms on the same trajectory, checks their sum against the evolved state and repeats at two step limits. These are numerical estimates for the chosen parameters. They concern one response coordinate. The total radiation retained on the shell has a separate energy budget.

## Exact sign test for the launch family

The signal has one sign even **between** the tested mixtures. This is a property of the isolated two-mode source on the stated interval. The [geometry bounds](GEOMETRY.md) make the clock and area factors in $j$ positive.

Let donor phase be $z=\omega s$ for donor proper time $s$. Use the decimal inputs in [the launch model](../wave_capture/simulate.py) as exact values. For donor positions $Q$ and velocities $v$ in the normalized state, set $G=(g_1,g_2)^T$ and $D_\nu=\operatorname{diag}(1,4)$. Then

$$
\frac{d}{dz}\begin{pmatrix}Q\\v\end{pmatrix} =
\begin{pmatrix}0&D_\nu\\-D_\nu&-GG^T/(2\omega)\end{pmatrix}
\begin{pmatrix}Q\\v\end{pmatrix},\qquad
\text{signal}=-G^Tv .
$$

For mixture factors in $[-1.5,2.5]$, the launch angle $\alpha$ interpolates or extrapolates linearly between the two reference angles. Using $|\sin\alpha|\le|\alpha|$ and $\cos\alpha\ge1-\alpha^2/2>0$ gives $-0.12<\tan\alpha<0.23$. Divide the starting position by $\cos\alpha$. By linearity it suffices to check positions $(1,-0.12)$ and $(1,0.23)$ with zero velocities.

[The rational check](launch_sign.py) covers $0\le z\le4\pi$ in 805 steps of length $1/64$. Let $A$ denote the generator times this step and $w\in[0,1]$ a fraction of a step. The maximum row sum of absolute entries of $A$ is at most $1/4$. At each rounded input the largest component has magnitude at most 2. The degree-15 Taylor series for $\exp(w A)$ acting on this input therefore has componentwise error at most $w\,4(1/4)^{16}/16!$ by a geometric tail bound. The exact flow contracts the Euclidean norm because the generator plus its transpose is negative semidefinite. The four-component error thus accumulates by at most twice the component tail plus $2\times10^{-25}$ for downward rounding per step.

On each step retain the constant coefficient of the signal polynomial and add only negative higher coefficients for a lower bound. At the first step the constant is exactly zero. Divide by $w$ there before applying the same test. The scaled remainder bound still holds after division and there is no initial state error. Subtracting the signal error leaves a positive lower bound in both slope tests. Thus $j>0$ for $0<z\le4\pi$, using the illuminated side at the cutoff. The overlap loss comes from differences in magnitude over time. This sign argument does not extend to arbitrary donor angles, an additional reflected wave or a changed donor law.

Run `python -B overlap.py` to check the rational sign argument and reproduce both numerical grids. The optional `--output PATH` writes the finer table.
