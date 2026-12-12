# How many coherent coordinates does one common receiver need?

A receiver that stores nearly the whole incident pulse can still miss a target requiring energy in **one fixed amplitude**. The distinction matters even with perfect timing, unlimited bandwidth and no internal damping. Here the receiver uses a prescribed real coupling, shared by every incident waveform. It starts with zero stored amplitude. The result concerns a finite write window only.

## Storage and coupling budget

Use $J=a^2j$, $z=X/\sqrt{2}$, $C=\sqrt{2}f^T$ and $y=J-Cz$. Thus $\dot X=-ff^TX+2fJ$. Including an optional prescribed skew rotation $\Omega^T=-\Omega$ gives

$$
\dot z=A z+C^TJ,\qquad A=\Omega-\tfrac12 C^T C,\qquad
\frac{d}{dt}\|z\|^2=J^2-y^2 .
$$

Let $F(t)=\Phi(T,t)$ propagate the undriven state from $t$ to $T$. The write map is $KJ=\int_0^T F C^T J\,dt$. Since $F'=-FA$, one has $(FF^T)'=FC^TCF^T$. Integration and Liouville's determinant formula give

$$
KK^T=I-F(0)F(0)^T,\qquad
\prod_i(1-\sigma_i(K)^2)=\exp\left(-2\int_0^T\|f\|^2\,dt\right).
$$

These singular values measure finite-time reachability. A Hankel analysis would also require a future output map. If every unit signal in an $m$-dimensional temporal subspace must store at least $\eta$ in squared norm, the min–max principle requires $\sigma_m^2\ge\eta$. This needs at least $m$ real coordinates and

$$
D=\int_0^T\|f\|^2\,dt\ \ge\ -\frac m2\log(1-\eta).
$$

A cap $\|f\|\le f_{\max}$ therefore requires $T f_{\max}^2\ge D$. Perfect capture of any nonzero signal is impossible at finite $D$. The subspace requirement includes **every superposition**. A finite collection of tested pulses alone does not imply that requirement.

## A sharp construction with no rotation

Take bounded piecewise continuous $h(t)\in\mathbb R^m$ with $\int_0^T hh^Tdt=I$. For $0<\eta<1$ solve backwards from $F(T)=I$,

$$
F'=\tfrac\eta2 hh^T F^{-T},\qquad
c=C^T=\sqrt{\eta}F^{-1}h,\qquad f=c/\sqrt2 .
$$

Then $FF^T=I-\eta\int_t^T hh^Tds\succeq(1-\eta)I$. This keeps the inverse regular throughout. Substitution gives $F'=Fcc^T/2$, exactly the backward propagator with $\Omega=0$. The captured amplitude is $z(T)=\sqrt{\eta}\int hJ\,dt$, so its energy equals $\eta$ times the energy of the orthogonal projection onto the template span. The construction saturates the integrated budget and satisfies $\|f(t)\|^2\le\eta\|h(t)\|^2/[2(1-\eta)]$. Peak minimization is a different problem. At $m=1$ the formula reduces to $2f^2=\eta h^2/(1-\eta+\eta\int_0^t h^2ds)$, with the familiar singular limit as $\eta\uparrow1$.

For a constant template vector on $[a,b]$ of width $\Delta$, put $c_b=\sqrt{\eta}F(b)^{-1}h$, $r=\sqrt{1-\Delta\|c_b\|^2}$ and $B=I-\Delta c_bc_b^T/(1+r)$. The exact within-bin control and updates are

$$
c(t)=\frac{c_b}{\sqrt{1-(b-t)\|c_b\|^2}},\qquad
F(a)=F(b)B,\qquad
z(b)=Bz(a)+c_b\int_a^b J(t)\,dt .
$$

Indeed the propagator to $b$ is $B$ evaluated at width $b-t$, and its product with $c(t)$ is $c_b$. Each bin costs $-\log r$. This works for continuous incident signals without approximating them as constant in the state update.

## The one-amplitude limit

Consider any one fixed linear passive output amplitude $LJ$ with $\|L\|\le1$, including any fixed lossless rotation then projection, even if many internal coordinates were used. For unit pulses $p,q$, write $\rho=|\langle p,q\rangle|$. The operator $pp^T+qq^T$ has largest eigenvalue $1+\rho$ by its two-column Gram matrix. Thus

$$
\min\{|Lp|^2,|Lq|^2\}\le
\frac{|Lp|^2+|Lq|^2}{2}\le\frac{1+\rho}{2}.
$$

The normalized sum after sign alignment attains the algebraic bound among contractions. A finite-budget implementation can approach it. A nonlinear, input-dependent or multi-time readout requires separate analysis.

## Test on the radiation launch

[templates.py](templates.py) starts from the [donor geometry and initial data](../drive/drive.py), evolves $\dot e=j^2-4He$ and $\dot H=a^{-2}-2\mu a^{-4}-4(1+e)e-j^2$, and partitions the rescaled radiation into storage and residual energy. This presumes both redshift as radiation, no reflected energy returning to the bulk, no scalar action during writing and no switching work. In these equations the prescribed receiver cannot change the total radiation or the trajectory. The code checks the Friedmann constraint, bulk mass balance, shell ordering at integration nodes and $a^4 e=\int J^2dt$. The dimensionless wall proper time starts at first light. The same clock runs to $T=0.01$ for everyone, including after each separate cutoff. Pulses are zero-extended without individual stretching or temporal alignment.

The design uses only the two donor factors $-1.5,2.5$, where $\alpha=\alpha_0+\lambda(\alpha_1-\alpha_0)$. Normalize each binned endpoint, then normalize their sum and difference to make the two templates. The two-mode gain is $\eta=0.999$. The other 15 factors test interpolation. A second group adds $\pi/2$ to each donor angle. Orthogonality of initial donor coordinates does not imply orthogonality of received pulses.

| Quantity | 17 factors in steps of 0.25 | Same 17 shifted by $\pi/2$ |
|---|---:|---:|
| Wall cutoff time | 0.008412–0.008450 | 0.008584–0.008615 |
| Stored fraction $\|z(T)\|^2/E_J$ | 0.9989324–0.9989999 | 0.7322678–0.7625150 |
| First-coordinate fraction | 0.9680993–0.9989273 | $1.80\times10^{-8}$–0.0348421 |

Here $E_J=\int J^2dt$. [TEMPLATES.json](TEMPLATES.json) records signed amplitudes divided by $\sqrt{E_J}$. The 32,768-bin receiver costs $D=6.907755$ with peak $\|f\|=279.88$ in these units. The first three singular values of the 17-column matrix of projected unit inputs in an orthonormal bin basis are 4.098992, 0.445119, 0.011222. The first two left singular vectors would retain 0.99999233 of the mean incident energy before applying the gain. This separate diagnostic uses all 17 signals and does not set the two endpoint templates. The third singular value and shifted trials argue against assuming an exact two-dimensional signal family.

For unit continuous endpoint pulses, let $G$ be the Gram matrix after projection onto all bin constants. Cauchy–Schwarz bounds the omitted overlap by $\sqrt{(1-G_{11})(1-G_{22})}$. We obtain $G_{12}=0.9381369511$ and residual bound $8.27\times10^{-8}$, hence a **one-amplitude ceiling of about 0.969069** for the worse endpoint. The sum coordinate of the implemented receiver approaches this limit. Its other stored coordinate cannot be counted in the same fixed amplitude.

With 16,384 bins and looser ODE tolerances the ceiling is 0.9690686082 versus 0.9690685169, peak 283.19 versus 279.88 and maximum change in stored fraction over all 34 trials $2.46\times10^{-6}$ or less. The residual estimate is analytic for exact time integrals. The trajectory solutions and quoted numbers use floating point without interval certification. The peak belongs to each discrete control and is more sensitive than the efficiencies. Finite slew, timing jitter, a physical clock and the energy cost of programming the coupling remain unmodeled.

Run `python check_gramian.py` and `python templates.py` here. `python templates.py --write` regenerates the table. See [source comparisons](SOURCES.md) for established results and limits of the analogy.
