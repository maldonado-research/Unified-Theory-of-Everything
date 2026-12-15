# Direct evolution in energy and momentum variables

Does the small difference of expansion rates in [the single-pattern calculation](SERIES.md) survive an independent time integrator? At $t=\delta=10^{-4}$ with marker contrast $0.01$, the answer is yes. The check uses the same launch and conformally round Gaussian metric. It evolves every oscillator explicitly and integrates the material energy and momentum measured by the normal to the Gaussian time slices.

| Reading | Direct evolution |
|---|---:|
| Derivative of Gaussian volume divided by $3 V_{\rm G}\delta^3$ | $+6.26150881\times10^{-5}$ |
| Material $\Theta$ at the pole divided by $\delta^3$ | $-6.22359435\times10^{-5}$ |
| Pole force | $-7.88020969\times10^{-5}$ |
| Pole comoving oscillator energy | $3.98484364\times10^{-12}$ |
| Minimum and maximum of $V_{\rm G}$ at $t/\delta$ | $0.985118616,\ 1.017430601$ |

The Gaussian volume $V_{\rm G}$ is integrated at fixed wall coordinate time. At the pole this time is also material proper time by symmetry. Away from the pole the proper clocks can differ. The [two material volume tests](CLOCKS.md) use their own synchronization.

## Conservative equations

Write $x=\cos\chi$, $y=1-x^2$, $h=a^{-2}e^{-2b}$ and $f=hy$. Put $\Gamma=U^t$, $w=U_x$, $H=b_t$, $u=\phi_t$. Let $D,W$ be the material components $T^{tt},T^t{}_x$, and $j=n\Gamma$. Then
$$
 D=R(4\Gamma^2-1)/3,\quad W=4R\Gamma w/3,\quad
 R=\sqrt{4D^2-3fW^2}-D,\quad
 s=\frac{W}{D+R/3}=\frac{w}{\Gamma},\qquad \Gamma=(1-fs^2)^{-1/2}.
$$
The spatial divergence of a vector with component $fA$ is $\mathcal B(A)=h[y(A_x+b_xA)-3xA]$. Using the [material stress balance and number current](LOCAL.md), the independent system is
$$
\begin{aligned}
 D_t&=-4HD-\mathcal B(W)-Fu,\\
 W_t&=-3HW-h[y(Ws)_x-4xWs]-R_x/3+F\phi_x,\\
 j_t&=-3Hj-\mathcal B(js).
\end{aligned}
$$
The extra connection in the momentum divergence subtracts $f(b_x+x/y)Ws$ from $\mathcal B(Ws)$. For each of the 16,384 modes integrate $A_k=(Y_k+i\pi_k)/\lambda_k$ by
$$
 (A_k)_t=-fs(A_k)_x+g(u+fs\phi_x)
       +i\Omega_k(j/\Gamma)^{1/3}A_k/\Gamma .
$$
Use the usual force $F=-g(j/\Gamma)^{4/3}\sum\lambda_k^2\operatorname{Re}A_k$. For the curvature equation evaluate the total stress in the Gaussian normal frame. The energy and isotropic pressure are $D+V+(u^2+f\phi_x^2)/2$ and $D/3-V+u^2/2-f\phi_x^2/6$. The flux and trace-free terms in $\mathcal L$ combine to $3f(W-u\phi_x)^2-f^2(Ws+\phi_x^2)^2$. The pole expansion is $H-hs$ at $x=1$.

## Resolution and checks

[The checker](check_second.py) uses Legendre–Lobatto angular orders 8, 12 and 16 with 32, 64 and 128 classical fourth-order Runge–Kutta steps to $\delta$, respectively. Three additional steps allow a quartic least-squares fit to the seven Gaussian rates centered at $\delta$ to locate both zeros. The angular integral is exact on interpolating polynomials up to floating-point error. It uses the orthogonality of Chebyshev polynomials of the second kind with the three-sphere weight.

The code works with changes from the initial energy, count and scalar data, separates the small curvature offset analytically, and uses extended real precision on the reference machine with complex double precision for the oscillators. Each reading in the first four rows agrees with the order-24 Taylor solver to better than $2\times10^{-8}$ relatively. Both zeros agree to within $2\times10^{-10}$ in $t/\delta$. The change between the coarsest two runs is about 16 times the change between the finest two for all four endpoint readings. Each run checks conservation of total count and reconstructs the comoving work at the pole directly from the complex modes. This comparison tests a particular small signal within the model. Agreement on the displayed scales gives no rigorous bound on the continuum error.
