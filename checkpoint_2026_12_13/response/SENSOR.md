# Delay only the measurement

A slow density measurement and a slow force can have different effects. In this comparison the receiver smooths its reading of the internal radiation component $D$. Once activated, the main force still responds immediately to the field. The result isolates the time available for **choosing when to start**.

Use the [guarded volume model](../../checkpoint_2026_12_12/autonomous/MODEL.md), cap $F\ge220$, zero bath exchange, $g=0.04$, $P=50$, $z_0=2.4\times10^{-6}$ and $\ell=2\times10^{-7}$. Write $M=(4.7/a)^2$, $X=x/M$, $z=D/M^2$. Introduce just one new state
$$
\tau\dot y=z-y,\qquad y(\text{first light})=0 .
$$
Replace $z$ by $y$ only in the starter gate $\chi=s([(y-z_0)/\ell]_0^1)$, $s(r)=r^2(3-2r)$. No independent energy, stress or sensing cost is assigned to $y$. We retain the prescribed pulse cutoff, zero initial scalar position and velocity, homogeneous geometry, and isolation afterward. Times below are in wall model units from cutoff.

| Sensor time constant | Sufficient conclusion for every angle of the two-mode launch |
|---|---|
| $0<\tau\le0.15$ | First bounce before 9.42, at $a>4.462$ with $\dot H>0.00049$ |
| $0<\tau\le3.2$ | First climb reaches the crest and clears the shoulder during contraction |
| $\tau\ge0.551$ | No bounce |

Thus **a successful first climb can coexist with failure to bounce for every angle**, throughout $0.551\le\tau\le3.2$. These are sufficient ranges. We do not assume the outcome is monotone in $\tau$. The [exact checks](check_sensor.py) use the launch and force estimates cited below and the [pressure bound](PRESSURE.md).

## Time of activation

While the gate is shut the unique solution has $\phi=u=0$. With $\lambda=0.01$, $\dot z=\lambda X^2\ge0$ and $0\le y\le z$. The [launch](../../checkpoint_2026_12_12/coherent/ANGLES.md) gives duration $0.0079<T<0.00882$ and the [writer](../../checkpoint_2026_12_12/autonomous/WRITE.md) gives accessible fraction above 0.9955. Since $a^4 e$ is nondecreasing during loading and constant while waiting after cutoff, $\dot z\le c=2\lambda(0.01303)$ until activation. In particular $cT<z_0$.

A lower bound on the radiation present at cutoff helps with the earliest release. Let $\xi$ be the squared donor mode norm, $s_d$ donor time and $E_c=a^4e$. The [donor identities](../../checkpoint_2026_12_12/drive/GEOMETRY.md) and [launch bounds](../../checkpoint_2026_12_12/coherent/ANGLES.md) give
$$
\mu\le4.3(1+\xi)^2+5.3,\qquad
E_c\ge(22.09-\mu)/2,\qquad
dt/ds_d<1.125/(1+\xi).
$$
Indeed in the mass formula use $E_0=0.9781151496823585$, $\sqrt{1+R^2}<4.82$, $0.895<k<0.912$ for $k$ equal to half the donor rapidity factor, and discard the negative binding term. For the clock use $\sqrt{1+R^2}k-E_0/R^2>4.18$, $1+e+H<1$. With $\int \xi\,ds_d<0.00102$, we have
$$
\int_{\rm pulse} E_c\,dt>6.245(0.0079)-4.3(1.125)(0.00102).
$$
The comoving bath energy is nondecreasing and ends below $0.0045(6.3524)$. Subtract that bound inside the integral, then multiply by $2\lambda/4.7^4$ to get $z(0)>1.65\times10^{-6}=z_m$.

Write $d$ for the first threshold time $y=z_0$. Until then $X=X(0)e^{-\lambda t}$, $X(0)>0.16088(4.699/4.7)^2$. Thus through $t=0.25$ or activation, $\dot z>v=0.000256$. Comparison to the filtered ramp gives
$$
vt+(z_m-v\tau)(1-e^{-t/\tau})\le y(t)\le
c[t+T-\tau(1-e^{-(t+T)/\tau})]\le c(t+T)^2/(2\tau).
$$
The lower comparison starts with zero sensor at cutoff, the upper with zero at first light. For increasing input the filter output decreases with its time constant, as follows by integrating the input derivative against $1-e^{-\text{age}/\tau}$. The lower bound gives $d<0.051$ at $\tau\le0.15$ and $d<0.25$ at $\tau\le3.2$.

In the latter range $d/\tau>0.072$. For $\tau\le0.01$ the upper ramp and $cT<z_0$ imply $d/\tau>1-e^{-T/\tau}$. For $0.01\le\tau\le3.2$, $c(T+0.072\tau)^2<2\tau z_0$ by convexity and the two endpoints.

## Why the field still climbs

Assume $\tau\le3.2$. Use $h=-H$. Through waiting and 0.035 further units,
$$
4.64<a\le4.7,\qquad 0.005<h<0.032,\qquad e<0.0136,\quad |x|,|u|<0.166.
$$
For a first exit integrate $\dot e\le nhe$, $\dot h\le n(1+e)e$, with $n=4$ while waiting and 6 thereafter. Use $\dot h=a^{-2}+2H^2+2e^2$ during radiation contraction by the constraint, then $\dot h\ge-a^{-2}$.

Follow the [transfer proof](../../checkpoint_2026_12_12/autonomous/TRIGGER.md) with these revised estimates. Set $W=0.00004$ and $q_1=0.136$, so the main profile has used fraction 0.00856 of its area at $\phi=q_1W$. Along increasing motion to this point within 0.008 of activation, integrating $\dot X=-\lambda X-(b/M)u$ gives
$$
X\ge X(0)e^{-0.258\lambda}-0.161(0.00856)-50Wq_1>0.1585 .
$$
Until the first exit below that bound, $\dot y$ is a filtered $\dot z$, hence
$$
\dot y\ge\lambda(0.1585)^2(1-e^{-d/\tau})>\ell/0.012 .
$$

For clarity, consider $r=t-d\le0.0055$ up to that exit or $\phi=q_1W$. The force $bx$ is strictly positive for $r>0$. The short-time integral argument of the transfer proof gives $u>0$ initially. Until a first subsequent zero, $u\le B(r)=\int_0^r bx\,dr'$ and
$$
u\ge B(r)(1-r-53000 r^2/2)>0
$$
by the positive cubic slope bound $V'\le53000\phi$ and $0<1-3h<1$. This excludes the zero, and the area bound excludes exit in $X$. Since $r/0.012<1/2$, we have $\chi\ge2(r/0.012)^2$. The starter gives $bx\ge7\chi$ so
$$
\ddot\phi+\dot\phi+53000\phi\ge14(r/0.012)^2 .
$$
A lower solution is $14r^4/[0.012^2(12+4r_*+53000r_*^2)]$ for $r_*=0.0055$. The forced oscillator kernel $e^{-r/2}\sin(\sqrt{53000-1/4}\,r)/\sqrt{53000-1/4}$ is positive here. This lower solution exceeds $q_1 W$ at $r_*$.

From $q_1 W$ through $W$, $|x|<x(d)-0.00127$. Indeed free growth adds at most $0.166[(1-2(0.032)(0.008))^{-1}-1]$, and the integrated subtraction in physical $x$ is at least $0.161(0.00856)$ since $2h-\lambda>0$ and $M\ge1$. Also $X>-0.003$ by subtracting the entire area $0.161+50W/2$ from $X(0)e^{-0.258\lambda}$. The energy $V+(x^2+u^2)/2$ loses at most $\int u\,d\phi$ through the crest since $2h>\lambda$. With loss at most $0.166W$ to this point and $V\le3V_b(W/0.0012)^2$, this gives $u>0.016$. The remaining transfer takes at most $0.9W/0.016$, closing the 0.008 estimate.

At $W$, $X\le0.16144-0.161e^{-0.008\lambda}<0.003$. Thereafter $|x|<0.004$ through the shoulder by dilution scaling and decay. A 32-bin upper sum gives $\int_0^{0.0012}\sqrt{2(0.0136-V)}\,d\phi<0.00014$. Thus after transfer and through the crest the scalar energy exceeds $0.9955(0.013)-0.00014-0.004^2/2>0.01277$, as $x(d)\ge x(0)$. The earlier climb and shoulder estimates give less than 0.0231 and 0.004 further units respectively. Together $0.0055+0.9W/0.016+0.0231+0.004<0.035$.

## Short sensor times

For $d<0.051$ sharpen the box through the shoulder to $a>4.69$, $h<0.017$, $e<0.01310$. To see this, until transfer ends by time 0.059,
$$
\dot h\le0.0466+(1+e)u^2,\qquad \dot e\le h(4e+u^2).
$$
Here the geometric term in $\dot H$ is bounded below by its value at $4.69$ with $\mu=9.402$. Thus $h\le0.01348+0.0466t+0.000007$ using $\int u^2dt\le0.166W$. After transfer the duration is under 0.028. With $I=0.00014+8(0.028)(0.00003)$, the radiation density then satisfies
$$
R\le\frac{0.0045(0.01303)+I+\lambda[0.166^2(0.059)+0.004^2(0.028)]}{1-4(0.017)(0.087)}+0.004^2/2<0.00024 .
$$
Here $u<0.028$ on the shoulder follows from the improved energy bound below. For a joint first exit include this velocity limit from the crest onward. Integrating, use $J=(0.01348+0.0466(0.059)/2+0.000007)0.059$ and $K=3I+4(0.00024)(0.028)$. This yields
$$
h<0.0168,\qquad e\le\frac{0.01303+0.017(0.166)W}{1-4J}+0.017K<0.01309 .
$$
With potential drop at most $0.008(0.00003)$ on the shoulder, $e-V<0.00037$ there. This closes the bounds, including the velocity and $a\ge4.699(1-0.017(0.087))$.

Apply the [turn cells](../../checkpoint_2026_12_12/autonomous/RETURN.md) with initial $(b,l,U,P)=(4.69,0.0168,0.028,0.00037)$, step 0.01 and drag lower bound 7.94. The same displacement estimate with horizon 10 keeps the distance to the minimum above 3.17. In 933 cells $l$ becomes negative, while $P<0.000565$, $b>4.462$ and the acceleration bound exceeds 0.00049 throughout. This establishes the first turn. No claim about subsequent expansion duration is needed here.

## Slow sensors

For $\tau\ge3.2$ the upper ramp keeps the switch closed through 0.23. While waiting, $\dot h>1/4.7^2$, so
$$
e(t)\ge0.013\exp(4(0.0134)t+2t^2/4.7^2).
$$
By 0.23 this gives $e(2+e)>1/[4(9.391)]$. The [energy exclusion](../../checkpoint_2026_12_12/coherent/GATE.md) rules out a later zero of $H$ regardless of the response. The radiation box above suffices through that time.

For a fixed duration $a_t=t+T$, Taylor expansion gives the sharper upper bound $c[a_t^2/(2\tau)-a_t^3/(6\tau^2)+a_t^4/(24\tau^3)]$. Evaluate it at each lower endpoint below and use monotonicity of the exact ramp for larger sensor times.

For $0.551\le\tau\le3.2$ the upper ramp gives $d>0.095$. Use the [pressure exclusion](PRESSURE.md). Its nonnegative climb condition holds by the transfer proof. To check $V\le V_b$ up to any possible turn, restrict to $a\ge\sqrt{2\mu}$, since below that radius $\dot H<0$. During contraction $e\le0.01303(4.7/a)^6<0.022$, hence $h<0.25$ by the constraint. On the far quadratic branch $w=u/(\phi_*-\phi)$ starts in $(0,0.1)$ and satisfies
$$
\dot w=0.0025-(8-3h)w+w^2 .
$$
Both endpoints point inward, so the distance to the minimum stays positive and decreases at any finite time. This supplies the pressure proof's potential bound. No microscopic relaxation rate or observational time scale follows from these model inequalities.

Two earlier deadlines are also informative. The same upper ramp forces $d>0.01030$ at $\tau\ge0.014$ and $d>0.058$ at $\tau\ge0.220$. The pressure comparison therefore excludes a bounce by 3.185 and by 4.604 respectively. In particular, for $0.014\le\tau\le0.15$ a bounce is guaranteed, yet it occurs later than all thirteen [guarded examples](../../checkpoint_2026_12_12/autonomous/LONG.md) with instantaneous sensing.
