# Following a tensor wave from the cloud to the receiver

The [previous optical calculation](../budget/TIMING.md) moved ray labels but left the wave evolution open. Here we propagate an actual **tensor-type metric perturbation** through spherical matter, falling dust and the vacuum gap to the receiving wall. We specify one family of linear responses for the matter. The [scalar perturbation](SCALAR.md) used in the expansion experiment obeys different equations.

## Which wave and which matter?

Use unit AdS length, $\kappa_5^2=1$, and the [static spherical metric](../budget/STATIC.md)
$$
 ds^2=N^2(-dT_i^2+dX^2)+r^2 d\Omega_3^2,\quad
 F=1+r^2-m(r)/r^2,\quad dX=dr/(N\sqrt F),\qquad X(R_e)=0 .
$$
Here $m$ is enclosed cloud mass, $M$ its total, $R_e$ the dust emission radius and $N=\sqrt F$ in the outer vacuum collar. The table below uses zero radial pressure. Keep the angular harmonic $\mathbb T^i{}_j$ transverse and traceless with rough Laplacian eigenvalue $-(k-2)$, $k=\ell(\ell+2)$. Write $\delta g_{ij}=2r^2 h\,\mathbb T_{ij}$ and take the mixed stress perturbation $\delta T^i{}_j=-2G h\,\mathbb T^i{}_j$. This is a local shear law with no independent initial tensor strain, $G=\chi\rho$. An [explicit material action](ELASTIC.md) realizes this sector and illustrates a stability difficulty outside it. A [collisionless response](STREAMS.md) can have memory.

The [tensor Einstein equation](SOURCES.md) gives
$$
 h_{T_iT_i}-r^{-3}(r^3 h_X)_X+N^2(k/r^2+2G)h=0.
$$
The bulk energy density $\tfrac12 r^3(h_{T_i}^2+h_X^2+N^2(k/r^2+2G)h^2)$ is positive for $G\ge0$. Its time derivative is $\partial_X(r^3h_{T_i}h_X)$. Energy comparisons across moving boundaries require separate flux terms. For $\Psi=r^{3/2}h$ the equation is $\Psi_{T_iT_i}-\Psi_{XX}+V_k\Psi=0$ with
$$
 V_k=N^2(k/r^2+2G)+3r_{XX}/(2r)+3r_X^2/(4r^2).
$$
Using $m'=2r^3\rho/3$ and the radial Einstein equation gives $r_{XX}/N^2=2r+2m/r^3+r(p_r-\rho)/3$. Therefore
$$
 \boxed{V_k=N^2\left[\frac{15}4+\frac{k+3/4}{r^2}
 +\frac{9m}{4r^4}+2G+\frac{p_r-\rho}{2}\right].}
$$
At $p_r=0$ the explicit density term cancels for **$\chi=1/4$**. The lapse, optical distance and enclosed mass remain. Even a [thin shell at this value](THIN.md) can reflect a wave. The calculation uses the full background at finite $M$, retaining terms linear in a separately supplied tensor amplitude. It does not calculate nonlinear wave energy feeding back into the geometry.

## Crossing the moving dust

Use [the matched trajectory](../budget/TIMING.md), fixing the exterior mass $\mu=9.39599058433817$, emission event and inward proper speed. Denote the retuned dust rest parameter by $m_d$, its proper time by $\tau$ and its radius by $R$. The outer wall at $a(t)$ uses proper time $t$ and retains the free background history of the previous run. Write $U=T_o-X_\mu$, $V=T_o+X_\mu$ in the exterior with $X_\mu'=1/F_\mu$ and $F_\mu=1+r^2-\mu/r^2$. Use $U_i=T_i-X$, $V_i=T_i+X$ in the core. A wall time labels the entire outgoing ray, including its crossing of the dust. In particular $U_i=L(t)$ and $V_{id}=2T_i-L$ at that crossing in the previous notation. Dots below always differentiate with respect to this **wall label**.

On a moving curve define $I=\dot U\,\Psi_U$ and $J=\dot V\,\Psi_V$ in the relevant chart. Their sum is the trace derivative. The outward normal derivative times the proper-time rate is $-I+J$. Let $D$ and $B$ be the traces of $\Psi$ at dust and wall. The [tensor junction laws](../../checkpoint_2026_12_14/tensor/JUNCTION.md) give $[\Psi]=0$ and $[n\Psi]=3[\beta]\Psi/(2R)$ at the dust, exterior minus interior, with $\beta_i-\beta_o=2m_d/R^2$. Hence
$$
 I_o=I_i+\gamma_d D,\quad J_i=J_o+\gamma_d D,\qquad
 \dot D=I_i+J_o+\gamma_dD,\qquad \gamma_d=3m_d\dot\tau/(2R^3).
$$
The receiving wall has no surface tensor stress. Its Neumann law on $h$ becomes
$$
 \dot B=2I_w+\gamma_w B,\quad
 \gamma_w=\frac{3}{2a}\sqrt{F_\mu(a)+\dot a^2}
          =\frac{3}{4a}\left(1/\dot U+F_\mu(a)\dot U\right).
$$
The moving wall and the donor use different clocks. The matching terms do not vanish simply because the surface matter has zero shear.

## Initial pulse and solution

Use $0\le t\le0.0008$. Initially the gap is quiet and the dust carries no incident tensor perturbation. On $T_i=0$ give $\Psi=P(U_i)$ and $\Psi_{T_i}=P'(U_i)$, so $\Psi_{V_i}=0$. This is purely outgoing characteristic data on that slice. A potential can scatter it immediately. Extend quietly ahead of the front and use the same compact bump behind it. The input is prescribed independently of the scalar material prediction. On the needed band put
$$
 b(s)=[4s(1-s)]^6\quad(0\le s\le1),\qquad b=0\ \text{outside}.
$$
For a given time let $r_s$ be the required starting radius, $q=\arctan R_e-\arctan r_s$, $q_0=L(t,0)$, with $L(t,0)$ denoting zero core mass. Write $\Delta$ for last minus first and subscript $e$ here for the first sampled value. Use $P(U_i(t))=b(s(t))$.

| Initial prescription | Argument $s$ |
|---|---|
| Fixed radial profile | $(q-q_{0e})/\Delta q_0$ |
| Translate to match the first ray | $(q-q_e)/\Delta q_0$ |
| Match both endpoints by translation and scaling | $(q-q_e)/\Delta q$ |
| Match every ray | $(q_0-q_{0e})/\Delta q_0$ |

The last option requires the full optical map. This is a diagnostic with prescribed data. The initial time derivative uses the appropriate outgoing speed in each background. The amplitude convention fixes $\Psi$ on the initial slice, so it does not hold local $h$ or pulse energy fixed.

The [solver](waves.py) integrates $4\Psi_{UV}=-V_k\Psi$ with $K=V_k/4$ on each side. For clarity let $u,v$ denote either null pair. In the initial core strip integrate $\partial_u\Psi=P'(u)-\int_{-u}^v K\Psi\,dv'$ along a constant $v$ starting at the initial slice or the quiet front, whichever is later. In the dust triangle $v\ge V_{id}(0)$ take the same derivative at the base of the triangle and subtract the additional integral up to $v$. Integrate this derivative from the dust boundary at the same $v$ using trace $D$. This gives the integrated $I_i$.

In the exterior strip below $V_w(0)$, $\partial_v\Psi=-\int_{U(0)}^u K\Psi\,du'$ by the quiet incoming condition. Integrate outward from $V_d(u)$ with trace $D$. Its value at the lower edge supplies $J_o$ after multiplying the derivative by $\dot V_d$. Update the integrated dust law until convergence. In the final wall triangle use the dust-triangle construction with the base data at $V_w(0)$ and trace $B$, updating the integrated wall law. The tested window satisfies $V_d(t_{\rm end})<V_w(0)$ and $V_{id}(0)>-U_i(0)$. No wall reflection returns to the dust during this computation.

All integrations of the field use cumulative trapezoids with characteristic edges on nodes. The triangular implementation is reused from [the previous transport code](../../checkpoint_2026_12_15/incident/transport.py). Each of the two interior directions along a timelike boundary has $n$ steps. The initial core grid in $v$ uses $n$ steps for the initial ray band plus $3n$ to reach the first dust value. The exterior grid uses $n$ steps along the dust plus $2n$ to the first wall value. The method uses increasing null labels, including at the moving edges. [A separate finite difference solution](TRANSPORT.md) tests the implementation.

## Numerical comparison

Use the [four density shapes](../budget/COST.md) at 240 preparation steps, each normalized to $M=\mu/100$. A and B refer to short and long preparation, S and C to static and clock upper densities. These are spherical test backgrounds. The material that created the earlier wave need not have this tensor law.

Take $\ell=20$ and report the largest absolute difference in $h$ on the wall divided by the peak of the empty-core reference. The first four columns use $\chi=1/4$. The last compares $\chi=1/2$ directly with zero, with every ray aligned, on the **same** massive background. The row values use 320 intervals.

| Shape | Fixed (ppm) | First (ppm) | Both ends (ppm) | Every ray (ppm) | Shear difference (ppb) |
|---|---:|---:|---:|---:|---:|
| A static | 887.08 | 246.45 | 20.792 | 0.01772 | 0.95791 |
| A clock | 889.19 | 248.75 | 9.624 | 0.01772 | 0.13532 |
| B static | 888.74 | 248.26 | 7.973 | 0.01772 | 0.29000 |
| B clock | 889.35 | 248.94 | 1.725 | 0.01772 | 0.01792 |

The residual after matching every ray includes the retuned dust. It does not isolate shear. To estimate the shear contribution alone, insert the unscattered $P$ in the difference of the two wave equations, retaining the direct outgoing correction. For the difference in $B/2$ this gives
$$
 -\Delta\chi\int_0^t \dot U_i(s) P(U_i(s))
 \int_{r_s(s)}^{R(s)}\frac{N\rho}{\sqrt F}\,dr\,ds .
$$
Compare this approximation with the full difference after converting both to the same wall amplitude. Its maximum discrepancy is below 0.06% of the peak difference in all four 320-interval tests. This is an empirical accuracy check on this interval.

[The CSV](waves.csv) stores $B(t)[a(0)/a(t)]^{3/2}/2$ (a constant multiple of $h$), with columns `fixed`, `front`, `scale`, `rays` as above and `soft`, `stiff` for the two shear endpoints after ray alignment. Recreate with `python -B experiment.py` in the pinned environment. [Trace replay](check_finite.py) and [refinements](check_refine.py) compare 80, 160, 320 and 480 steps. Changes between the last two are below 0.02% in the tabulated metrics. Holding 200 wave steps and changing the preparation from 120 to 480 steps changes the metrics by less than 0.025%. These are numerical estimates, without interval error guarantees.

This experiment measures a tensor waveform relative to another tensor waveform. A pure tensor perturbation has zero linear expansion perturbation in this wall model. None of these ratios updates the [scalar expansion residual](../synchronization/PREDICTION.md).
