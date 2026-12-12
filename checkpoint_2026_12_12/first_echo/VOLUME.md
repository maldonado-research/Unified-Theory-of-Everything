# The return result depends on how the interaction couples to expansion

The [first-echo theorem](RETURN.md) permits a wide range of radiation returning from the bulk. It relies on the adjusted interaction reaching exactly $g=B_*$. We give a counterexample to inferring that interaction from the early history. It uses **one explicit change of coefficient**, at a scale chosen to make the comparison transparent. We do not infer this scale from observations.

## A pair of actions with identical histories to the snapshot

Keep the same incoming signal, reservoir, mirror distance 2.5, field potential and all other terms of the [moving-volume action](../wave_capture/WALL.md). With $q=a^3$ replace the coefficient of $\dot q(A_{\rm lead}+Y)$ by

$$
g_{\rm new}(\phi,q)=g_{\rm adjusted}(\phi)-\epsilon f((a-S)/S),
\qquad S=10^{58},\qquad \epsilon=10^{-27}.
$$

Here $f(\xi)$ is zero below 0, $3\xi^2-2\xi^3$ from 0 to 1 and one above 1. Use the homogeneous material convention $a=n^{-1/3}$ with fixed comoving number. The coefficient differs by at most $\epsilon$ in the dimensionless normalization. This is a small change in the coefficient, with no assertion that the change in the action integrated over the enormous volume is small. The scale $S$ and the response are chosen inputs.

Take the same late data as in [the echo proof](RETURN.md), further requiring $R_0<10^{130}$ and that the earlier history never reached $S$. The latter holds on the simulated first contraction and subsequent monotone expansion to $a_0<10^{35}$. The actions and equations agree up to $S$. In varying the term $\dot q\,g(A_{\rm lead}+Y)$ at fixed bath field, the terms proportional to $\dot q\,g_{,q}$ cancel between the two Euler derivatives. The switch contributes no new $g_{,\phi}$ on the plateau. Put $w=f((a-S)/S)$ and keep the small differences explicitly,

$$
\beta=\int_{\phi_*}^{\phi}b(s)\,ds+\epsilon w,\qquad
d=D-B_*+\epsilon w,\qquad C=(\beta+d)/2 .
$$

As long as no waves arrive, the equations of the [adjusted well](../wave_capture/RECOLLAPSE.md) remain valid with these variables and $\dot d=-3Hd+\epsilon\dot w$. In particular $P=-\beta bu-3HC^2$. Directly subtracting $\epsilon$ from $B_*\simeq0.00464$ in binary64 would erase the change. The following argument uses inequalities.

## The switch completes before any echo

Let $x=\phi-\phi_*$, $u=\dot x$, $E=(u^2+m^2x^2)/2$, $m=0.05$, $e=E+r$ and $b_{\max}=10^{-8}$ in $|x|\le0.1$. Up to $2S$, $a^4r\ge R_0$ gives

$$
H^2\ge(2R_0-a^2)/a^4>0,\qquad
\eta(2S)-\eta_0\le\frac{2S}{\sqrt{2R_0-4S^2}}<2\times10^{-6}.
$$

The lower bound rules out a turn before reaching $2S$. It also precludes a first echo there since $\eta_0<4.6$. To check continuation, the pre-switch estimates give $e_S\le s_0(a_0/S)^4<1.9\times10^{-100}$ and $L_S+d_S^2\le10^{-10}r_S$, where $L$ and $s_0$ are defined in the earlier well proof. Throughout the switch $-|d_S|\le d\le\epsilon+|d_S|<1.01\epsilon$ by the integrating factor. Completing a square gives

$$
\dot E=-(1+b^2)u^2-3H(u+bd/2)^2+3Hb^2d^2/4 .
$$

Integrating over $\Delta\log a=\log2$ bounds $E<5.4\times10^{-71}$. After the switch $E+b_{\max}^2 d^2/8$ is nonincreasing during expansion. Thus $E<7\times10^{-71}$, $|x|<2.4\times10^{-34}$, $|\beta-\epsilon w|<2.4\times10^{-42}$ and $|C|\le1.01\epsilon$. These bounds close the well assumption by continuity.

From $S$ onward the upper boundary $H=10^{-28}$ points inward. There $r>4\times10^{-57}$ by $e=(H^2+y-\mu y^2)/(1+\sqrt{1+H^2+y-\mu y^2})$ with $y=a^{-2}$. The terms $9HC^2<10^{-80}$, $3|\beta b u|<5\times10^{-70}$ and $y\le10^{-116}$ cannot overcome the radiation term in $\dot H$. The solution starts below that upper boundary and the variables stay finite on finite proper-time intervals.

## A positive lower bound on expansion

On the final plateau let $k=9\epsilon^2/16$, $F=1+y-\mu y^2$, and define

$$
K=\operatorname{asinh}(H/\sqrt F)-\tfrac32(\beta^2-\epsilon^2).
$$

The derivative of the second term removes the potentially troublesome velocity term $3\beta bu$. Since $F+H^2=(1+e)^2$,

$$
\dot K=(y-2\mu y^2)(1+e)/F-3u^2-4r+9HC^2 .
$$

At $2S$, $H>60k$ and $K>k/2$. On the plateau $|\beta-\epsilon|\le10^{-6}\epsilon$, $C\ge3\epsilon/8$ and $y\le k^2/100$. A first contact with $K=k/2$ would imply $0.49k<H<0.51k$ by inversion. But at that boundary

$$
3u^2+4r\le6e\le3(H^2+y)<0.82 k^2,
\qquad 9HC^2\ge9(0.49k)(3\epsilon/8)^2>1.10 k^2 .
$$

Thus $\dot K>0$ there. The region persists, with $H>k/3$. The remaining conformal time is bounded by $3/(2Sk)<0.00027$. In particular the complete history has $\eta<4.601$ and cannot receive the echo at 5. This proves the assumed absence of a return by excluding a first arrival. The argument presumes no other source of incident radiation.

As in the [base stability proof](../wave_capture/BASIN.md), $d,y$ decay exponentially and the decreasing scalar energy with its $d^2$ correction forces $u,x\to0$ on the invariant limit set. The limiting equation for $H$ has its unique positive attractor at

$$
H_\infty=\frac{2k}{1-k^2}\simeq1.125\times10^{-54}.
$$

The construction shows why a bound on a possible source reply cannot replace a physical law for the pressure. It does not prove that arbitrarily small perturbations at fixed launch data change the outcome. In particular this argument needs both $S\ll\sqrt{R_0}$ and $Sk\gg1$. It also supplies no stability result for spatial perturbations or a measured value of any cosmological parameter.
