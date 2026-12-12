# How to reproduce the comparison

From this directory, with the [repository requirements](../../requirements.txt) installed, run

~~~sh
python check_ports.py
python check_wall.py
python simulate.py
~~~

The first two scripts use SymPy. The last runs both resolutions of the simulation and compares against [RESULTS.json](RESULTS.json). Keep assertions enabled. Use `--output /tmp/wave.json` to save a separate run. [figure.py](figure.py) uses optional Matplotlib 3.10.8 to draw the chart from the record. It plays no role in the checks.

## Fixed starting point

Ricardo Maldonado's [HDblast wave study](https://github.com/maldonado-research/HDblast/tree/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212) and [the shared launcher and potential](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_PULSE_STORAGE_20261212/field/check.py) supply the dimensionless inputs. The launcher selects the center and half_positive oct_mesh rows. The upstream [input hashes](https://github.com/maldonado-research/HDblast/blob/6efc381d7fadd3948c82d4624c35d205d5ddd8bc/research/HDBLAST_RESONANT_CAPTURE_20261212/inputs.sha256) and the following SHA-256 values identify the reference calculation and data.

~~~text
fadcfe9fbe67dc73b6036c93eef55e267eddd9ee25a26e3f5199253baff79365  live/check.py
65cbc41e796da84e3b621a42ca8576624389f37b8e3b7a0ca7e883024b908609  scan/results.json
~~~

[simulate.py](simulate.py) specifies the full input locally. The two frequencies are $\omega=1511.7043847258083$ and $4\omega$. For donor time $s$ in $[0,4\pi/\omega]$, define two vectors $X,v$ with initial data $(\cos\alpha,\sin\alpha)$ and zero, frequency matrix $\Omega$, and $G=(66.53692346204019,116.64192840712242)$. Evolve

$$
X'=\Omega v,\qquad v'=-\Omega X-G(G^Tv)/2,\qquad
M=E_0(1+|X|^2+|v|^2)/2,\quad E_0=0.9781151496823585.
$$

The archived reference evaluates a matrix exponential. We integrate the modes alongside the shell and donor. The angular mixture is $\alpha=\alpha_0+f(\alpha_1-\alpha_0)$ with the archived angles 0.01452122900046797 and 0.09640482586421788. Use quarter steps between $-1.5$ and $2.5$ inclusive. The references are $f=0,1$.

The initial wall radius is 4.7, the donor radius is 0.999 times this and the initial mass parameter is $4.7^2$. The first light time is determined by a radial null ray in the initial gap. The receiver starts in vacuum contraction with $a^2=4.7^2-\tau^2$. At first light set $\phi,u,r,A,B,D$ and the conformal clock to zero. With donor radius $R$, rapidity parameter $\lambda$, radial velocity $v_R$, and $\beta_R=\sqrt{1+R^2+v_R^2}$,

$$
\begin{aligned}
R'&=v_R=\sqrt{1+R^2}\sinh(\lambda+\log(M/E_0)),\\
\lambda'&=-R\beta_R/(1+R^2)-2M/R^3,\qquad
\mu=4M(\beta_R-M/R^2),\\
B_s&=\beta_R+v_R-2M/R^2,\qquad \frac{ds}{d\tau}=\frac{B_s}{a(1+e+H)},\qquad
j=-\frac{ds}{d\tau}\sqrt{E_0/a^3}\,G^Tv .
\end{aligned}
$$

Start with the outward root of the mass equation. Keep the sign of the input amplitude. At the end of the pulse set $j=0$ and hold $\mu$ fixed. All reported elapsed proper times start there. We assume the donor no longer affects the exterior solution after transmission. The computation checks separation and the untrapped source during illumination. The post-pulse trajectory is a continuation of the surface equations with the prescribed mass. It does not solve another donor collision, bulk scattering or a return wave.

The coupling is $b=95[(10^6\phi)^2+0.01]^{-0.1}/[1+(10^6\phi/69)^2]$. The potential rises as $0.01272\,s^2(3-2s)$ for $s=\phi/0.0012$ up to 1. A shoulder of width 0.00003 joins it to the quadratic well of [the stability proof](BASIN.md). The exact interpolation and its derivative appear in the potential function. Two controls recover the earlier results by removing the volume corrections in the force and outgoing amplitude and setting the interaction pressure to zero.

## Numerical checks and limitations

* DOP853 uses donor steps no larger than 1/128 and 1/480 of the pulse duration, then wall time steps no larger than 0.00022 and 0.00006 during the climb and 0.12 and 0.05 through elapsed time 25. Relative tolerances are $3\times10^{-11}$ and $4\times10^{-13}$. The calculation stops a failed climb at the first reversal of the field. Successful runs must cross the shoulder, have one upward zero of $H$ and be expanding at 25.
* During the pulse an independent mass integral uses $\mu'=-2E_0(G^Tv)^2 B_s$. The energy check compares $e$ with the accumulated incident energy and pressure work divided by $a^3$. The stored residual is the larger absolute error of the Friedmann and energy checks across the accepted time steps through the reported endpoint. The numerator of the missed fraction is $\int a^3 r_Y^2d\tau$ over illumination and the denominator is $\int a^3j^2d\tau$. Frictional heat is separate.
* After 25 the reference cases have $\phi>0.16$ and expand. Integrate $\log a,\phi-\phi_*,u,\log r,\eta$ using the positive Friedmann root and the exact dilution $d=d_{25}(a_{25}/a)^3$. Compute the small primitive difference directly in log field with ten-point Gaussian quadrature. The program checks it at the join against adaptive quadrature. Curvature is computed as $\exp(-2\log a)$, avoiding extraction from the tiny difference between the density and $H^2$ terms.
* The two late integrations use BDF and Radau with relative tolerances $10^{-8}$ and $2\times10^{-10}$. The maximum relative spread in $H$ on 160 common log-spaced times through 12,000 is below $7\times10^{-8}$ in the stored runs. Both check the assumptions of their corresponding proofs. These are floating-point diagnostics with shared equations. They supply no rigorous trajectory enclosure or independent physical validation.
* The late numbers in [the echo test](ECHO.md) are based on analytic bounds applied at the numerical snapshot. No integration to the future turnaround or through an echo is claimed. An unmodeled stress larger than the extremely small curvature term can matter for the remote outcome.

The HDblast numerical inputs are adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The implementation changes the equations for wave retention, the donor solver and the late variables. The [upstream code license](HDBLAST_LICENSE.txt) is retained.
