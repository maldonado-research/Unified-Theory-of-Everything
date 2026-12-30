# Scalar return from a collisionless population

This comparison uses the **uniform** direction distribution, a prescribed quiet scalar incident wave, and the part of the difference linear in cloud mass and linear in wave amplitude. The two clouds have the same equilibrium. One consists of circular streams and the other of [soft layers](../../checkpoint_2026_12_19/compression/SIGNAL.md) with zero pressure slope. The reference can grow. Use a fixed degree $\ell\ge2$ on a finite strip and short times. This calculation is separate from the [five tensor modes](ENERGY.md).

## Calculating the local transfer

Use the [conserved pairing](RECIPROCITY.md) and the incident and test jets $(X,P),(Y,Q)$ in [the orbit sum](SUM.md). Take $\kappa_5^2=1$ and $dM=2r^3\rho\,dr/3$. Here all reconstructed metric and Hamiltonian amplitudes in the following formulas carry a factor $r^{3/2}$, including **after** taking a physical radial derivative. For example the symbol $A_r$ represents $r^{3/2}\partial_r A_{\rm physical}$. Write $c=1+r^2/(3f)$, $f=1+r^2$. Use the metric formula in [RECIPROCITY](RECIPROCITY.md) with the sign of $s$ positive in the incident shift, negative in the test. For $i$ denoting incident and $t$ test put
$$
 F_{i,t}=\mp sB_{i,t}/f-A_{r,i,t}+(r^2/f)H_{r,i,t}+(3cr/f)H_{i,t}.
$$
The soft displacements follow from
$$
 \begin{pmatrix}
 (s^2-1-4r^2-k/3)/f^2&kcr/f\\
 1/r&s^2
 \end{pmatrix}
 \binom{\xi}{\eta}=\binom{F_i}{-f A_i/r^2}.
$$
Integrating its displaced density against the test by parts gives $F_t\xi-kc A_t\eta$. Equivalently these two coefficients are the mixed derivatives of the layer action in displacement and metric. The second row of the displacement equations acquires multiplier $kc r^2/f$ to make the displacement Hessian symmetric after scaling the first row to the form displayed.

For a stream, vary the metric test Hamiltonian against the forced trajectory. With $(a,b,d,e)$ denoting the scaled $(h,h_{p_r},h_r,h_j)$ only in this paragraph, $n$ the great-circle harmonic, $z=s+in$, the scaled angular momentum change is $j_1=-in\,a_i/z$. Use
$$
 D=b_i+in\,a_i/(2r),\quad p_1=\frac{-4D/f-zd_i}{z^2+4},\quad
 r_1=\frac{zD-fd_i}{z^2+4}+\frac{j_1}{2r},\quad
 \theta_1=\frac{e_i+d_i/(2r)}z+\frac{p_1}{2r}.
$$
The average motion term is
$$
 \mathcal K=-\frac1f\left\langle d_t r_1+b_t p_1+e_t j_1+
 a_t\left(-in\,\theta_1-\frac{2in\,a_i}{r^2z}\right)\right\rangle.
$$
The last term comes from the two transverse deflections in [the impulse calculation](STABILITY.md). The factor $1/f$ is the circular particle number normalization. With both fixed-state contact terms included, the shell coefficient is
$$
 K=\frac9{km r^3}\left[\mathcal K-F_t\xi+kcA_t\eta
 -B_i B_t-\frac{r^2}{f}\left(5-\frac{r^2}{f}\right)H_i H_t\right].
$$
The received difference is $\int K\,dM$ with the Green function as test. The $r^{-3}$ removes the two amplitude scalings. The [implementation](kinetic.py) and the independent [flux projection](check_reciprocity.py) agree on the tested basis. The [partial fractions](SUM.md) identify the stream poles. The positive real pole of the soft denominator must be distinguished from free particle motion. No cancellation of a possible growing coupled **scalar** mode at finite mass has been proved.

## The leading scalar signal

Write $K=(X,P)\,D_s\,(Y,Q)^\top$. The matrix is symmetric and even in $s$ by the orbit sum and the displacement Hessian. With the degree fixed,
$$
 D_s=\begin{pmatrix}
 -\dfrac{4r^2+5}{5rf^2}+O(s^{-2}) &
 -\dfrac{15r^4+39r^2+20}{10r^2f^2 s^2}+O(s^{-4})\\
 -\dfrac{15r^4+39r^2+20}{10r^2f^2 s^2}+O(s^{-4})&
 \dfrac r{5f^2s^2}+O(s^{-4})
 \end{pmatrix}.
$$
For a reproducible derivation put the stream terms over $z$ and $z^2+4$ and the fluid term over its monic quartic. Divide each numerator from the highest power downward through $s^{-2}$ using [exact coefficient recursion](check_front.py). Odd orbit moments vanish. For even powers two, four and six use $k/3$, $k(3k-4)/15$, $k(3k^2-12k+16)/21$ from the finite uniform sum. All positive powers cancel.

Divide out the incident and test wave values locally, or use linearity on the normalized jets. For the direct outward wave $P/X=-s+O(1/s)$. On return to the inner gap the Green test has $Q/Y=-s+O(1/s)$ and in transmission it has the opposite sign. Hence
$$
 K_{\rm return}\longrightarrow-\frac{3r^2+5}{5rf^2},\qquad
 K_{\rm through}\longrightarrow-\frac1{rf}.
$$
At $r=1$ these are $-2/5$ and $-1/2$. [Finite checks](check_shear.py) include exact rational local jets through degree 48. The limits need not be uniform as $\ell$ grows.

The [direct Green propagator](../../checkpoint_2026_12_27/quiet/THEORY.md) supplies a further $1/(2s)$ and the travel delay. Thus a layer acts to leading order by **one** time integration of the arriving front, compared with five for the stiff versus soft fluid test. The rational local terms after cancellation have bounded causal tails for fixed degree on a compact regular annulus. The vacuum wave and its spatial derivative divided by $s$ have the same delayed prompt plus bounded-tail decomposition as in the vacuum case of [the characteristic argument](INVERSE.md). With fifth-order incident onset the scalar return of one layer begins at order six. An extended smooth density requires another integration over depth. In the inner vacuum the earlier [tidal calibration](../../checkpoint_2026_12_28/response/DETECTOR.md) applies to this master difference. These statements use a matched soft reference. They provide no finite-mass scalar stability test or real-world sensitivity estimate.
