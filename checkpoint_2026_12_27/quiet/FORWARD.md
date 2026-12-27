# A controlled pulse through initially quiet matter

## What changes since the [compression study](../../checkpoint_2026_12_19/compression/SIGNAL.md)?

The previous wave already occupied the cloud on the initial slice. Here both the perturbation and the material motion vanish ahead of an incident front. We prescribe a vacuum wave from inside the cloud's inner radius. [The source calculation](RELATED.md) explains what this requires at a timelike boundary. No autonomous emitter has been constructed.

Use the same five-dimensional Einstein model, AdS length and $\kappa_5^2$ equal to one. We compare two otherwise identical experiments, one with a fraction of the material stiff ($\sigma=1$) and one entirely soft ($\sigma=0$). The pressure slope $\sigma$ is taken at fixed layer spacing. Both share the same spherical geometry, incident field, equilibrium pressure, dust trajectory and receiver clocks. The leading difference is of order wave amplitude times cloud mass. Divide out both factors. The launch is normalized to a unit **master** pulse for each degree. We do not divide the expansion by the quiet marker signal used in Edition 46. Only the linear coefficient is computed. The normalization need not be an admissible finite wave.

Use $x=\arctan r$, $u=T-x$, $v=T+x$. In the core set
$$
 z=(u-u_0)/d,\quad s=(v-u_0)/2,\quad x=s-dz/2,\qquad
 u_0=-1.3606566873456074,\quad d=0.00016857444798801247 .
$$
The input at $s=0.30$ is $G(z)=[4z(1-z)]^5$ for $0\le z\le1$ and zero elsewhere. Give zero data on $z=0$. The last interior vacuum segment is $s=s_c=(1.3611806159131705-u_0)/2$. We call it the collar. The clock window ends before a reflected signal can return from the wall to the dust.

For the forward test distribute mass across $0.40\le x\le1.30$. Set $t=(x-0.40)/0.90$. Use three distributions of mass per unit $t$, in **inner, middle, outer** order,
$$
 b_{ij}=t^{i-1}(1-t)^{j-1}/\mathrm B(i,j),
 \qquad(i,j)=(5,15),(10,10),(15,5).
$$
Set $\rho=3b_{ij}/(2\cdot0.90\,r^3 f)$ within this band and zero elsewhere, $f=1+r^2$. The populations overlap. Each single column has unit mass. In mixtures each population has mass $1/3$. These are independent fluid layers with no radial restoring stress. Restriction to a short interval and finite angular degrees does not establish material stability.

## Retarded evolution

The [solver](front.py) uses two characteristic coordinates. Let $J_z,J_s$ integrate from 0 and 0.30 respectively in their own coordinates. For each degree $\ell$ use $k=\ell(\ell+2)$ and $V=(k+3/4)\csc^2 x-\sec^2 x/4$. Then the incident field satisfies
$$
 \Phi=G-(d/2)J_zJ_s(V\Phi),\qquad
 \partial_x\Phi=-G'/d+\tfrac12 J_s(V\Phi)-(d/4)J_z(V\Phi).
$$
The derivative is at fixed $T$. The integral operator has sup norm bounded by $(d/2)\int_{0.30}^{s_c}\sup_z|V(s-dz/2)|\,ds$. For the largest degree this simple bound may exceed one. Repeated integration of ordered variables supplies factorial denominators, giving a convergent continuum series on the rectangle.

At each fixed $x$, evaluate $\Phi,\partial_x\Phi$ along $s=x+dz/2$. Solve the [matter equations](../../checkpoint_2026_12_19/compression/SIGNAL.md#how-the-difference-drives-gravity) for $\zeta_0,Z_0$ then $X,L$, each with zero initial displacement and rate. For a system $\ddot y=Ay+F$ iterate $y=d^2J_z^2(Ay+F)$. Interpolate the material coefficients back to $x=s-dz/2$ before applying the density. The source is $D_x+E$ in the same conventions. Because $\partial_x=\partial_s/2-\partial_z/d$ and the wave operator is $2\partial_z\partial_s/d$, the difference obeys
$$
 \phi=(d/4)J_zD-\tfrac12J_s D+(d/2)J_zJ_s(E-V\phi).
$$
There are no lower-end terms since $D$ vanishes there. This avoids taking derivatives of the sharp density profile. Evolve through the cloud panel $0.40\le s\le1.30+d/2$ and the remaining vacuum panel. In the retarded domain the field difference is zero for $s<0.40$. At $s_c$, $J_z D=0$.

Integrals use polynomial interpolation at interior Gauss–Legendre nodes. We use 22 nodes in $z$, 64 in the common wave's $s$ interval and the cloud panel, and 22 on the outer panel. We use the [same dust and wall map](../../checkpoint_2026_12_19/compression/RESPONSE.md) at the three degrees, with 160 equal steps of receiver time. To double the receiver grid we also raise the orders to 28 and 88. All calculations use the empty-core geometry for the propagation of the difference itself. The initial spherical mass shift is common and feedback of $\phi$ into its own material source is higher order.

## An independent check of the radial weighting

The [short-time calculation](THEORY.md) predicts the response from radial moments and time integrals of the **common wave only**. The [comparison](check_front.py) uses the first three terms. For clarity, put $S=A+2rh$, $a_i=A+c_i$, $b_i=Ac_i-2mB_i/r$, $n_1=-2S-4r^2$ and $n_2=S^2+rV'-4r^2V$. The coefficient after $C_2$ is
$$
 C_4=n_2+a_0^2+a_1^2+a_0a_1-b_0-b_1+n_1(a_0+a_1)
 -(n_1+a_0+a_1)V/2+(3V^2-V'')/8 .
$$
Primes denote $x$ derivatives. Integrate these terms at fixed radius, then sample on the collar. With 26 and 72 nodes the maximum discrepancy over the three profiles for each degree, divided column by column by the absolute peak, was as follows.

| Degree | $C_0$ only | Through $C_2$ | Through $C_4$ |
|---|---:|---:|---:|
| 20 | $9.62\times10^{-7}$ | $4.68\times10^{-13}$ | below $3\times10^{-13}$ |
| 48 | $5.24\times10^{-6}$ | $1.43\times10^{-11}$ | below $3\times10^{-13}$ |
| 96 | $2.17\times10^{-5}$ | $2.39\times10^{-10}$ | below $3\times10^{-13}$ |

The comparison shares the incident solver. It independently tests the matter response and integration of the gravitational source up to the collar. Near roundoff it cannot distinguish truncation error from arithmetic error. Agreement here gives no bound on the inverse at the wall.

## What can we estimate?

For the three profiles the leading weighted masses $\int f^2(1+w)r^{-7}dM$ are approximately $41.67345,4.06271,0.46049$. Normalize them to sum to one. Writing $\alpha$ for the three stiff fractions gives the target
$$
 R\simeq0.90208808\alpha_{\rm inner}+0.08794388\alpha_{\rm middle}
       +0.00996804\alpha_{\rm outer}.
$$
This is strongly biased toward the inner population by the physics of this pulse. It differs from the average fraction by mass.

At the last time, divide the paired expansion by the predicted contrast if all three populations were entirely stiff. Let $b$ be the resulting row of three weights minus the normalized theoretical weights. Both sum to one before subtraction. The largest absolute bias on the unit cube is $\sum|b_j|/2$, by choosing just the positive or just the negative entries. On both grids this is below $7\times10^{-7}$ at all three degrees. A signal error bounded by $\delta$ in units of the exact calibrated denominator adds at most $\delta$ to this bias. An uncertain denominator needs a separate analysis. These are numerical comparisons with a fixed model. The denominator itself is tiny.

## Why full recovery can fail

In [signals.csv](signals.csv), each row is a proper time followed by collar and wall coefficients for the three profiles at degrees 20, 48 and 96. Form the wall matrix by stacking degrees in that order, dividing each block by three times the largest absolute single-profile value in that block. Call the result $M$. Each degree contributes 161 samples.

Fix $v_3=1$. Solve $(Mv)_i=0$ on the last rows at 20 and 96. The [exact rational check](check_design.py) gives
$$
 v\simeq(0.005464547232385361,-0.16939833679535435,1)^t,\qquad
 \|Mv\|_\infty < 1.6\times10^{-12}.
$$
Compare the positive and negative parts of $v$. Both lie in the composition cube. In one the outer population is fully stiff, in the other entirely soft. If the error on each normalized reading can reach $8\times10^{-13}$, opposite half-differences can make all the data identical. The worst possible maximum fraction error is then exactly one half, even with every sample, because guessing one half always attains this bound. This certificate concerns the stored decimals. The maximum gap is below the change of the individual wall columns between grids. We cannot claim the exact gap survives in the continuum.

For an additional check use equal-weight least squares on all normalized readings. Generate the finer data at the common times with fractions $(0.2,0.8,0.4)$, using the same normalization constants from the first matrix. The unconstrained fit with the first matrix gives approximately $(0.73,-15.70,97.83)$. Its largest and smallest singular values differ by a factor of about $2.05\times10^{11}$. Clipping would conceal failure. The [grid comparison](check_wall.py) tests that the error occurs. In contrast, the predicted weighted fraction is 0.254760 on both grids to six decimal places. This suggests testing the weighted response first.

[An alternative using the return signal](ECHO.md) · [Reproduction instructions](../../docs/VERIFICATION.md#quiet-cloud-edition)
