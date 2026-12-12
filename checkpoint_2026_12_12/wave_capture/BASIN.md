# When does the wall keep expanding after the pulse?

For the wall radiation model with $B(0)=0$, one late state satisfying the inequalities below is enough to establish continued expansion and convergence to a positive constant Hubble rate. The argument is conditional on that state and on the homogeneous equations continuing to apply. It does not require a numerical integration to infinite time.

## Assumptions and equations

Use dimensionless wall proper time $\tau$, $H=\dot a/a$, $y=a^{-2}$, $\theta=3H$ and $u=\dot\phi$. After illumination set both incident amplitudes to zero, hold the bulk mass parameter $\mu\ge0$ constant and assume all outgoing bath energy remains in the radiation component $r$. The bath has no incoming signal at any future time. Use the quadratic well and the **unshifted** primitive

$$
\begin{aligned}
\phi_* &= 0.001215+\sqrt{0.02544/0.0025},\qquad
V=\tfrac12m^2(\phi-\phi_*)^2,\qquad m^2=0.0025,\qquad \gamma=1,\\
b(\phi)&=\frac{95(X^2+0.01)^{-1/10}}{1+(X/69)^2},\qquad X=10^6\phi,\\
B(\phi)&=\int_0^\phi b(z)\,dz,\qquad B_*=B(\phi_*),\qquad k=\frac{9B_*^2}{16}.
\end{aligned}
$$

Here $D$ is the bath boundary variable, $C=(B+D)/2$, $E_\phi=u^2/2+V$ and $e=E_\phi+r$. The interaction pressure after the drive ends is $P_{\rm int}=-3HC^2-Bbu$. The system is

$$
\begin{aligned}
\dot y&=-2Hy,\qquad \dot D=-3HD,\qquad \dot\phi=u,\\
\dot u&=-(3H+\gamma+b^2)u-m^2(\phi-\phi_*)-3HbD,\\
\dot r&=-4Hr+\gamma u^2+(bu+3HC)^2,\\
H^2&=e(2+e)+\mu y^2-y,\\
\dot H&=y-2\mu y^2-(1+e)\big(3u^2+4r-9HC^2-3Bbu\big).
\end{aligned}
$$

In particular $\dot e=-H(3u^2+4r-9HC^2-3Bbu)$, which preserves the constraint. The radiation equation preserves $r\ge0$.

## Limiting state and linear stability

Set $y=D=u=0$ and $\phi=\phi_*$. The remaining equation is $\dot r=-4H(r-kH)$. Along the expanding branch $H^2=r(2+r)$, the unique positive equilibrium for $0<k<1$ is

$$
H_*=\frac{2k}{1-k^2},\qquad
r_*=\frac{2k^2}{1-k^2},\qquad P_{{\rm int},*}=-\frac43r_*.
$$

At this point the expansion supplies power through negative interaction pressure. The outgoing bath power per unit volume, $9H_*^2 B_*^2/4$, balances dilution $4H_*r_*$. This is a property of the boundary law and its pressure prescription. It gives no measured value for a cosmological constant.

On the constraint surface use coordinates $(y,D,\phi,u,r)$. In this order the linearization is block lower triangular. Its eigenvalues are $-2H_*$, $-3H_*$, the two roots of

$$
\lambda^2+(3H_*+\gamma+b(\phi_*)^2)\lambda+m^2=0,
$$

and $-4k$ from differentiating $-4H(r-kH)$ along the constraint. Each real part is negative. For orientation, numerical quadrature gives $B_*\simeq0.004636894$, $H_*\simeq2.41884\times10^{-5}$ and $r_*\simeq2.92539\times10^{-10}$. The proof below uses wider analytic bounds.

## A sufficient set of late conditions

At one time $\tau_0$ after the pulse, require the constraint, $r\ge0$, and

$$
\begin{aligned}
0<y&\le k^2/16,\qquad \mu y\le1/2,\qquad k/2\le H\le0.1,\qquad |D|\le B_*/8,\\
|\phi-\phi_*|&<0.1,\qquad
L=E_\phi+\beta^2D^2/8<1.25\times10^{-5},\qquad \beta=3\times10^{-9}.
\end{aligned}
$$

These are sufficient conditions. A trajectory outside them needs a separate test.

**Bounds on the coupling.** Write $X_*=10^6\phi_*>3\times10^6$. The beta integral gives

$$
I=\int_0^\infty\frac{X^{-1/5}}{1+(X/69)^2}\,dX
=\frac{69^{4/5}\pi}{2\sin(2\pi/5)}.
$$

The numerator in $B_*/(95\times10^{-6})$ lies between $(X+0.1)^{-1/5}$ and $X^{-1/5}$. Integrating their difference without the denominator bounds the error at small $X$. Using $69^2/X^2$ for the large-$X$ weight bounds the tail. Thus

$$
0\le I-\frac{B_*}{95\times10^{-6}}
\le \frac54(0.1)^{4/5}+\frac56\,69^2 X_*^{-6/5}<0.199 .
$$

Consequently $0.0046<B_*<0.0047$ and $1.19\times10^{-5}<k<1.25\times10^{-5}$. In the specified well $X>3\times10^6$, so $b\le95\cdot69^2 X^{-11/5}<\beta$ and $|B-B_*|\le0.1\beta<B_*/8$. It follows that $|B|<0.0053$ and $3B_*/8\le C\le5B_*/8$ while the conditions hold.

**The field stays in the well.** For $H>0$, both $y$ and $|D|$ are nonincreasing. Completing a square yields

$$
\dot L=-3H(u+bD/2)^2-(\gamma+b^2)u^2-\tfrac{3H}{4}(\beta^2-b^2)D^2\le0 .
$$

Reaching $|\phi-\phi_*|=0.1$ would cost $V=1.25\times10^{-5}$, exceeding the initial $L$.

**The expansion rate stays between the stated bounds.** At $H=k/2$, the constraint gives

$$
e=\sqrt{1+H^2+y-\mu y^2}-1\le 5k^2/32 .
$$

Hence $3u^2+4r\le6e\le15k^2/16$, whereas $9HC^2\ge9k^2/8$. Also $|u|\le\sqrt5\,k/4$ implies $|3Bbu|<10^{-5}k^2$. Since $y-2\mu y^2\ge0$, the acceleration equation gives $\dot H>0$ there.

At $H=0.1$, the constraint and $L$ bound give $r\ge\sqrt{1.01}-1-1.25\times10^{-5}>0.0049$. Now $9HC^2\le5k/8<8\times10^{-6}$, $|u|<0.005$ and $|3Bbu|<3\times10^{-13}$. With $y<10^{-11}$ the acceleration equation gives $\dot H<0$. These inward signs exclude a first exit. The constraint bounds $r$ above, so the solution stays in a bounded region of smooth evolution for all future proper time.

**Convergence.** The lower bound on $H$ forces $y,D\to0$ exponentially. On the compact closure of the trajectory, $L$ has a limit. Every trajectory in its limit set has $\dot L=0$ and therefore $u=0$. With $D=0$, the scalar equation then forces $\phi=\phi_*$. It follows that $r-\big(\sqrt{1+H^2}-1\big)\to0$. The equation for $H$ now reads

$$
\dot H=-4\sqrt{1+H^2}\big(\sqrt{1+H^2}-1-kH\big)+o(1).
$$

On the bounded positive interval for $H$, the limiting right side points toward $H_*$ and is bounded away from zero outside every fixed neighborhood of $H_*$. Thus $H\to H_*$ and $r\to r_*$. Finally $a(\tau)\ge a(\tau_0)\exp[k(\tau-\tau_0)/2]$ bounds the remaining conformal time by

$$
\int_{\tau_0}^{\infty}\frac{d\tau}{a(\tau)}
\le\frac{2\sqrt{y(\tau_0)}}{k}.
$$

The conclusion concerns this homogeneous, unshifted model with no returning bath wave. Instabilities of spatial modes, a coupled bulk evolution and microscopic realization of the assumed bath lie outside the proof.
