# Predicting the launch from a shared switch

## A forward test

Two regions of a closed shell in five-dimensional gravity have the same initial energy but slightly different marker abundance. Their transfer of energy to a scalar starts at different times. The observable here is the coefficient $\theta$ of their linear equal-clock expansion contrast in one scalar harmonic. The [earlier inverse problem](../../checkpoint_2026_12_15/incident/00_READ_FIRST.md) computed a special incident wave by requiring this contrast to vanish over the first transfer interval. Can we specify useful data without solving that problem separately for each degree?

We used a common trigger law and inferred an approximate rule from a short-time expansion. The receiver and source are presumed to share a clock calibration, an angular seed and the early material parameters. The prediction uses the activation state and geometry of the first ray. It is **designed to suppress this response**, with no fitting of the waveform or gain to the numerical output. It is a prediction inside the specified model. Nothing in the calculation requires real sources to select these conditions.

Use the [previous material equations](../../checkpoint_2026_12_15/incident/receiver.py) with the same memory term, dust trajectory and central benchmark. The reference interval is $0\le t\le0.00080$ in receiver proper time. The smoothed activation is the clamped cubic $3y^2-2y^3$ on $[0,1]$, continued by constants, averaged at $(1+2\epsilon)y-\epsilon-\epsilon s$ with weight $315(1-s^2)^4/256$ on $[-1,1]$. Here $y=(d-d_*)/w$, $d_*=2.4\times10^{-6}$, $w=2\times10^{-7}$, $\epsilon=0.025$. Use unit marker variation as the derivative normalization, with $\delta d_*=-4d_*/3$ and $\delta X_*=-2X_*/3$. These are linear coefficients. They cannot be used at unit physical amplitude.

## Three choices based on the gate alone

Let $x=\arctan r$ on the initial static core slice $T=0$, $U_i$ the outgoing ray label mapped to receiver proper time, and $x_0=-U_i(0)$. Use

$$
 h=\frac{w}{0.01X_*^2}=0.0007689402\ldots,\qquad
 z=\frac{x_0-x}{h\,\dot U_i(0)},\qquad \dot U_i(0)=0.21071414\ldots .
$$

The initial data are $\Phi=p(x)$ and $\Phi_T=-p_x$. These are outward characteristic data on the slice. The nonzero potential can subsequently scatter the signal. They vanish at and ahead of the front. Use a smooth cutoff farther in, beyond the band that can arrive during the test. The forward trajectory determines the **sampling grid** for the test. The launch itself can be evaluated at any prescribed $x$ in the band.

Write $S(z)$ for the rounded gate, $I=\int_0^z S$, $J_2=\int_0^z I$, $\lambda=\ell(\ell+2)$, $F_*=50X_*/(a_*/4.7)^4$, $l=-4d_*/(3\cdot0.01 X_*^2)$, $B_*=\lambda/(3a_*^2 h_{m*})$, $\Lambda_*=2\lambda(\lambda-3)/(9a_*^{7/2})$. Other symbols are as in [the derivation](LIMIT.md), where $z$ also denotes scaled receiver time. The two scaled variables agree at leading order.

1. The simplest prescription uses $\sigma=lS$ and $\psi=lI$.
2. Retaining the motion of the trigger and regular forcing gives $\sigma=lS+h(2I-4zS/3)$ and $\psi=lI+h(10J_2-4zI)/3$.

Both prescribe

$$
 p=\frac{h F_*^2}{\Lambda_*}
 \left[(2\beta_*-B_*/3)I\sigma-B_*S\psi\right] .
$$

The first is proportional to $I S$. The quiet expansion starts proportional to $I^2$. After propagation the leading response of the wave is proportional to its time integral with opposite sign. This is the reason for using the **same** gate in the two places.

3. [The first correction](next_order.py) also includes the varying background, wave and dust transport, and the difference between the two time labels. At narrow widths its relative error decreases quadratically under the assumptions of the expansion. At benchmark width it **slightly worsens** the second result. Terms formally of higher order include large derivatives of the scalar potential. We therefore tested the following distinct approximation.

## One material history for every angular degree

[Integrate](material.py) the homogeneous matter equations locally from activation with the full scalar restoring force, donor depletion, gate and memory. At the same time evolve the scalar variation with the local marker held at its initial fractional value $N=1$, dropping spatial gradients and perturbed expansion feedback. In the notation of the [full system](../../checkpoint_2026_12_15/causal/inversion.py), set $\Delta=\delta e-3HJ=0$ in the pressure only. Here $J$ denotes momentum. With $\chi$ the scalar variation, $s=\dot\chi$, $u=\dot\phi$, $V$ the material potential and $F=(XB-Z)/(a/4.7)^4$,

$$
 \dot s=-3Hs-V''\chi+\delta F,\qquad
 \dot J=-4HJ-2us/3+4V'\chi/3,\qquad M=J+u\chi .
$$

Keep the material variation of $X,d,Z$ and the full variation of the transfer force, including $4F/3$ from the unit marker. There is **no angular degree** in these ordinary differential equations. Form two histories

$$
 P=-3\beta J,\qquad Q=-M/(3a^2 h_m) .
$$

Take $\mu_s=\ddot U_i(0)/(2\dot U_i(0))$. Use the diagonal $L$ returned by combining the [three propagation integrals](next_order.py) with $-(G_*-1)\beta_*-(\dot A/A)_*$ from [the wall response](LIMIT.md). Evaluate the following at $\tau=hz(1-h\mu_s z)$,

$$
 \boxed{p(x)=\frac{9a(\tau)^{7/2}}{2\lambda(\lambda-3)}
 \left[\dot P+\lambda\dot Q+L(P+\lambda Q)\right](\tau).}
$$

The [angular calculation](ANGLES.md) shows $L=L_0+L_1\lambda$ exactly. Thus just three time functions multiply $1,\lambda,\lambda^2$ in the numerator. Put $D=-\Delta_{S^3}$ and take marker map $D(D-3)\Psi$ for an earlier common seed $\Psi$ without degrees zero or one. Then the source can form this scalar launch with $\Psi,D\Psi,D^2\Psi$. This counts angular operations on the seed. It does not count metric reconstruction, computation of the local history, or the effort of distributing the seed.

The formula agrees with the first correction at fixed degree. Against the zero-contrast construction of [LIMIT.md](LIMIT.md), the omitted $K\chi$ and $3u\dot b$ in the scalar equation cost $O(h e_h)$ in the forcing and $O(h^2 e_h)$ in velocity, with $e_h=|l|+h$. Dropping $\Delta/3$ in the momentum derivative costs $O(h^3 e_h)$. Thus the change to $\dot P+\lambda\dot Q$ is $O(h^3 e_h)$, as is freezing the propagation coefficient on the order-$h^2 e_h$ term. The improved answer at finite width is numerical. There is no universal extra asymptotic order. The full receiver during verification evolves its marker, pressure, gradients and metric freely.

## Measurements in the model

Measure $\max_t|\theta_{\rm launched}(t)|/\max_t|\theta_{\rm quiet}(t)|$ on the same grid. The quiet solution includes the material response with zero initial wave. At degree 20 its peak is $3.6104628921\times10^{-5}$. The table gives **fractions** of that degree's own reference peak.

| Degree | Intervals | Simplest | Retained | First correction | Local material |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 400 | 0.01763 | 0.003403 | 0.003440 | $2.06\times10^{-8}$ |
| 20 | 800 | 0.01900 | 0.001719 | 0.001754 | $3.86\times10^{-7}$ |
| 48 | 400 | 0.01904 | 0.001673 | 0.001723 | $2.24\times10^{-6}$ |
| 96 | 400 | 0.01911 | 0.001607 | 0.001711 | $8.85\times10^{-6}$ |
| 200 | 400 | 0.01937 | 0.001336 | 0.001681 | $3.81\times10^{-5}$ |

The first three columns integrate the initial velocity by trapezoids. The last uses its analytic primitive, described below. Grid testing is most extensive at degree 20. These are sampled peaks, without certified continuum error bars. At degree 20 reducing width and observation time together by factors two and four, holding activation fixed, gives $9.63\times10^{-8}$ and $2.40\times10^{-8}$ in the last column with 400 intervals. Neither the small-width expansion nor the tests establish uniform accuracy at unbounded angular degree.

### Deliberately break the alignment

Replace $z$ by $z-\Delta z$ on the **initial slice**. This moves the launch inward, keeping its shape and normalization. It leaves a larger quiet band. It differs from translating the entire vacuum history in [the last edition](../emitter/TIMING.md).

| Shift as % of $h\dot U_i(0)$ | Residual as % of quiet peak, degree 20, 800 intervals |
| ---: | ---: |
| 0 | 0.00003861 |
| 0.01 | 0.03699 |
| 0.1 | 0.36921 |
| 1 | 3.66146 |
| 5 | 17.63187 |

The limiting residual at scaled end time $Z$ for the simplest law is $1-[I(Z-\Delta z)/I(Z)]^2$ (take $I=0$ before onset). Its initial slope is $2S(Z)/I(Z)$, about 3.70 here. A nondecreasing gate makes the leading difference largest at the end. Precise relative alignment matters even for modest suppression.

## Numerical controls and reproduction

[Prediction test](check_prediction.py) · [Material test](check_local.py) · [Propagation](predict.py) · [Sample export](export_samples.py)

The forward solve passes the Cauchy data through the core, moving dust, vacuum gap and outer wall. The initializer explicitly selects the freely driven branch. No call to the inverse transport or zero-contrast solver enters these predictions. The [separate asymptotic test](check_limit.py) uses a constrained reference for comparison.

For purely outgoing data $\int_{U_0}^U\Phi_T\,dU=p(-U)-p(-U_0)$ on $T=0$. In the code `exact=True` applies only this identity. The potential, interfaces and material still evolve numerically. At degree 20 the local rule gives residuals $3.86276,3.86147,3.86099$ in units of $10^{-7}$ on 200, 400 and 800 intervals. The largest difference on common nodes between the last two grids is $4.11\times10^{-10}$. Direct velocity quadrature instead gives $8.88\times10^{-6},2.15\times10^{-6},4.77\times10^{-7}$, revealing the danger of integrating an almost cancelled quantity. Its full signed history changes at second order. Richardson extrapolation on common nodes, before taking absolute values, checks agreement with the analytic primitive. These controls share the underlying propagation code.

Run in this directory in the [pinned environment](../../docs/VERIFICATION.md). Use `python -B export_samples.py /tmp/shared.csv` with a new output path. The file gives scaled time and signed expansion histories relative to the quiet peak.
