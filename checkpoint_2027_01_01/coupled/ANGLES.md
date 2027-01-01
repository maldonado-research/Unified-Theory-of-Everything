# Angular transport along an orbit

For one axial quadrupole the kinetic equation requires **two real amplitudes on each radial particle trajectory**. This reduction is exact within the linearized spherical model. One amplitude feeds the gravitational current and the other feeds the shear. Dropping either one can change the result even when its initial angular average vanishes. For a fixed higher axial harmonic of degree $\ell$ there is a corresponding reduction to $\ell$ real amplitudes. Continuous energy and radial momentum still have to be resolved.

## Quadrupole

Use the [axial conventions](../front/AXIAL.md). A dot denotes differentiation in coordinate time and a prime on a background field denotes differentiation in optical radius $z$. Let
$$
 J=P_\theta^2+P_\phi^2/\sin^2\theta,\qquad
 E^2=P_z^2+N^2(1+J/r^2),\qquad W=E/N,\qquad v=P_z/E,\qquad h=\frac{N^2}{Er^2}.
$$
Here $P_i$ are canonical momenta and $h$ is a scalar rate factor distinct from the metric amplitudes $h_t,h_z$. Write $D=\{\cdot,E\}$. On a static geodesic $E,J$ are conserved. Its radial equations are
$$
 Dz=v,\qquad DP_z=\frac{N^2Jr'/r^3-NN'(1+J/r^2)}{E}.
$$
There is no division by $v$ at a turning point. For $X_\phi=\sin^2\theta\cos\theta$, $X_\theta=0$, $X_{ab}=\nabla_{(a}X_{b)}$ on the unit sphere, define
$$
 B=X^aP_a=P_\phi\cos\theta,\qquad
 Y=X_{ab}P^aP^b=-P_\phi\sin\theta\,P_\theta .
$$
Angular indices in this formula are raised with the unit sphere metric. Since $D$ acts on these angular variables as $h\{\cdot,J/2\}$, the exact identities are $DB=hY$ and $DY=-JhB$.

The [geometric preparation](../front/GEOMETRIC.md) uses the differentiated equations. Decompose the kinetic perturbation as $\dot g=B b+Y a$. For the equilibrium $f(E,J)$ the transport source has the same form $B s_b+Y s_a$, where
$$
 \begin{aligned}
 s_b&=v f_E N^2\dot Z/r^4,\\
 s_a&=-\frac{h f_E(\dot R+\dot S)+2 f_J[(1-v)\dot R+(1+v)\dot S]}{2r}.
 \end{aligned}                                                        \tag{1}
$$
Indeed $\{f,B\}=-f_E DB-2f_J Y$, and the radial momentum shift in the definition of $g$ cancels the term proportional to $v f_E \dot A_z DB$. Thus, along a radial characteristic,
$$
 \frac{db}{dt}=Jh a+s_b,\qquad \frac{da}{dt}=-h b+s_a .                  \tag{2}
$$
For geometric launch, $g=0$ and $h_z=0$ initially. The undifferentiated transport equation evaluated on that slice gives
$$
 b_0=v f_E N^2 Z_0/r^4,\qquad a_0=-(h f_E+2 f_J)h_{t,0}/r^2.
$$
For an undifferentiated evolution of $g$ the same formulas (1)–(2) hold with the dots removed from the metric sources and zero initial amplitudes in this experiment.

For two times $s\le t$ let $\chi(s,t)=\sqrt J\int_s^t h(\tau)\,d\tau$. Define
$$
 M_2(\chi)=
 \begin{pmatrix}
 \cos\chi & \sqrt J\sin\chi\\
 -\sin\chi/\sqrt J & \cos\chi
 \end{pmatrix}.
$$
The solution is $M_2(\chi(0,t))(b_0,a_0)^T+\int_0^t M_2(\chi(s,t))(s_b,s_a)^T\,ds$ evaluated on the orbit. Use the continuous limit of $\sin\chi/\sqrt J$ at $J=0$. Both angular factors then vanish. When the backward orbit crosses the leading null ray before reaching the initial slice, start with zero data at that crossing. Substituting this integral into the field equations retains the history of both metric channels and the master variable $Z$.

At the **receiving** point the mean of $P_aP_b$ over tangential momentum angle is $J\Omega_{ab}/2$. The fourth angular mean contracted with $X_{ab}$ gives $J^2X_{ab}/4$. Odd powers average to zero. With $d^3p$ the physical momentum volume after azimuth integration,
$$
 \dot L_t=-\frac{N}{2}\int J b\,d^3p,\qquad
 \dot L_z=\frac{N}{2}\int vJ b\,d^3p,\qquad
 \dot U=\frac14\int \frac{J^2 a}{W}\,d^3p.                               \tag{3}
$$
The $v,N,W$ in (3) are endpoint quantities. Those in (1) vary throughout the past integration.

## A current check independent of the wave equation

The measure in (3) equals $\pi\,dP_z\,dJ/(Nr^2)$. At fixed $J$ the radial canonical flow is divergence-free. Integrate the first equation of (2) with weight $-\pi J/2$. The term containing $s_b$ is odd in $P_z$ and the other source gives
$$
 \partial_t(r^2\dot L_t)-\partial_z(r^2\dot L_z)
  =-\frac{\pi}{2}\int J^2 h a\,dP_z\,dJ=-2N^2\dot U .
$$
This is the time derivative of the angular conservation law that propagates the metric constraint. At launch $\dot L_t=0$. The initial $\dot L_z$ need not vanish. At fixed physical transverse momentum $\partial_{p_r} f=N v f_E$. Integrating by parts gives
$$
 \dot L_z(0)=-\frac{N^2 Z_0}{2r^2}
   \left(2P_t-\int f\,p_r^2p_\perp^2\,d^3p/W^3\right).
$$
Matching the equilibrium stress still permits different values of this fourth moment.

## Higher axial harmonics

Here is an analytic extension for a single fixed degree $\ell\ge2$. It assumes the [same axial field equations](../front/AXIAL.md) with $\lambda=(\ell-1)(\ell+2)$, smooth coefficients and a compact massive distribution. The formulas use the conventional spherical harmonic identities, including the [addition theorem](https://dlmf.nist.gov/14.30.E9). The coupled numerical quadrupole experiment does not test higher multipole evolution.

Take $X_a$ to be the rotated gradient of a real scalar harmonic and keep the definitions of $B,Y$. The identity $DB=hY$ and source (1) still hold, but $DY$ no longer closes on $B$ in general. Along a great circle with positive angle coordinate $\sigma$ oriented by particle motion,
$$
 Y=\sqrt J\,\frac{dB}{d\sigma}.
$$
After projecting on the current and shear at the receiver, the matrix for one source element at lag angle $\chi$ becomes
$$
 M_\ell(\chi)=
 \begin{pmatrix}
 K_\ell &-\sqrt J K_\ell'\\
 4K_\ell'/(\lambda\sqrt J)&-4K_\ell''/\lambda
 \end{pmatrix},
 \qquad K_\ell(\chi)=\frac{P_\ell'(\cos\chi)}{P_\ell'(1)} ,               \tag{4}
$$
where $P_\ell$ is a Legendre polynomial. Primes on $K_\ell$ mean differentiation in $\chi$, and primes on $P_\ell$ mean differentiation in its argument. Use the two rows inside the same characteristic integral as before and then apply (3). Only the projected amplitudes are asserted in (4). For $\ell>2$ repeatedly multiplying these two by two matrices at intermediate times would incorrectly discard unmeasured angular components.

To see (4), average over a uniform oriented great circle and origin on it. By rotational invariance and parity the vector and trace-free tensor outputs at fixed position and $J$ lie in the same axial harmonic as the input. The proportionality constants can therefore be obtained by contracting against that harmonic and integrating over position, equivalent to this orbit average. The factor $B/\sqrt J$ is a normal derivative of the scalar harmonic along the great circle up to a fixed sign. The circle normal is a common unit tangent to the sphere at both points. In the addition theorem differentiate both points in this normal direction. The first derivatives of their dot product vanish and its mixed derivative is one. The resulting normalized autocorrelation of $B$ is $K_\ell$. The addition theorem sums over orders, and rotational averaging gives the same normalized correlation for each order separately.

Differentiate in the source angle $-\chi$ or the receiver angle to replace a $B$ by $Y$. The two derivatives give opposite signs. Divide each output by its zero-lag diagonal norm, using $-K_\ell''(0)=P_\ell''(1)/P_\ell'(1)=\lambda/4$. This gives precisely (4). For $\ell=2$, $K_2=\cos\chi$ and (4) reduces to (2) in integrated form.

### How many angular amplitudes?

The derivative of the Legendre generating function gives
$$
 \sum_{\ell\ge1}P_\ell'(\cos\chi)z^{\ell-1}
 =(1-ze^{i\chi})^{-3/2}(1-ze^{-i\chi})^{-3/2}.
$$
Let $n=\ell-1$, $c_i=(2i+1)\binom{2i}{i}/4^i$. Then
$$
 K_\ell=\sum_{i=0}^n w_i e^{im_i\chi},\qquad
 m_i=2i-n,\quad w_i=\frac{c_i c_{n-i}}{P_\ell'(1)}>0,\quad \sum_i w_i=1 .
$$
For each radial orbit with $J>0$ evolve
$$
 \frac{dQ_i}{dt}=i_{\rm c}m_i\sqrt J\,h Q_i+s_b-i_{\rm c}m_i\sqrt J\,s_a,\qquad
 Q_i(0)=b_0-i_{\rm c}m_i\sqrt J\,a_0 ,
$$
where $i_{\rm c}=\sqrt{-1}$. Conjugate orders pair, so this needs only $\ell$ real amplitudes. The outputs for (3) are $b=\sum_i w_i Q_i$ and $a=4\sum_i i_{\rm c}m_i w_i Q_i/(\lambda\sqrt J)$. They obey $db/dt=(\lambda/4)Jh a+s_b$, yielding the conservation law with $-2$ replaced by $-\lambda/2$.

This count is minimal for a linear finite-state realization of the **single-orbit projection** with arbitrary vector inputs. Choose $\ell$ impulse angles $s_j$ before a cut and $\ell$ observation angles $t_k$ after it, distinct modulo $\pi$ in each set. The matrix $K_\ell(t_k-s_j)$ is a product of two invertible exponential Vandermonde matrices and the positive diagonal weights. It has rank $\ell$. Factoring the responses through the state at the cut therefore requires at least $\ell$ real dimensions. Smooth narrow inputs give the same rank by continuity. This bound concerns the angular response to arbitrary sources on one trajectory. The gravitational equations couple many trajectories and restrict the sources.

### Consequence for the leading contrast

For a fixed harmonic the leading [geometric argument](../front/GEOMETRIC.md) carries over. Keep $k_{sa}=L X_a$ in proper radius and use $k_{ab}=2\partial_s(r^2L)X_{ab}/\lambda$ to impose zero divergence. Then $h_{t,0}=2(r^2 L)'/\lambda$, $Z_0=-2r^2 L$ and $\alpha=-2cpr_*/\lambda$ for the same optical edge $L=c(z_*-z)_+^p$, $p\ge3$. The shear projections at zero lag are independent of $\ell$. In (4) the shear-to-shear entry differs from unity by $O_\ell(\chi^2)$ and the other channel's contribution to shear starts at $O_\ell(\chi/\sqrt J)$. Since $\chi/\sqrt J=O(d)$ for the massive paths within the first-arrival strip of delay $d$, the first correction from differentiating the angular factors of the shear is odd and has zero instantaneous shear projection. The source containing $\dot Z$ still contributes only at the next order. In the stationary equation the bounded factor $\lambda/2$ multiplying $r(\dot R-\dot S)$ changes no order of the feedback estimates. Thus the launch and path terms for $\Delta\dot R$ retain the factors $\alpha/(4p)$ and $-\alpha/(8p)$ multiplying $N_*^2\Delta I_*d^p$. In the same tidal convention this gives
$$
 \Delta\mathcal E=-\frac{c}{8\lambda}
  \frac{r_*N_*^2}{r_oN_o^2}\,\Delta I_* d^p+O_\ell(d^{p+1}).
$$
Consequently changing the harmonic alone and compensating for $\lambda$ measures the same leading velocity integral. Higher harmonics can still differ at finite delays. The error estimate is for fixed $\ell$ and gives no uniform high-degree limit.

## Checks

[check_angles.py](check_angles.py) verifies the canonical angular flow, generating coefficients through $\ell=12$, and the radial conservation factors. Direct averages over transverse direction for $\ell=2,\ldots,9$ use three tilted harmonic axes, seven lag angles and each input channel separately. A different calculation evolves the original canonical angular coordinates and the kinetic source in a prescribed smooth nonconstant metric, then compares against a radial phase integral at four times for each of three initial radial momenta. These are transport checks. They impose no self-consistency condition on the prescribed test metric.

[check_stream.py](check_stream.py) tests the actual [compiled kinetic operator](stream.cpp) with prescribed inputs. For $r=1.2+z$ and $N=1$ the orbits in Cartesian space are straight. At lag $s$ the earlier radius $R_s$ and radial velocity $V_s$ satisfy
$$
 R_s^2=r^2-2rvs+\beta^2s^2,\qquad V_s=(rv-\beta^2s)/R_s,\qquad
 \cos\chi=(r-vs)/R_s,\qquad \frac{\sin\chi}{\sqrt J}=\frac{s}{r E R_s},
$$
where $\beta$ is total physical speed. These formulas, quadratic intersections with the two fronts and complex-step differentiation of test distributions give an independent way to evaluate the histories. The code integrates in physical momentum magnitude $p=p_{\max}\sin u$ with $0<u<\pi/2$. It supplies two illustrative distribution polynomials for the reference and difference branches of the operator. These are test inputs independent of the self-gravitating sphere.

The nine points include crossing the incoming edge and ending the integral at the outgoing edge. At each point compare the shear and radial current from the geometric launch, then repeat for prescribed cubic polynomial fields. Raising the independent quadrature from 24 to 32 nodes per axis changes every reading by less than $5\times10^{-12}$ relatively. Using 16 energy, 20 direction and 12 lag nodes in the compiled operator, the maximum relative differences over both branches at 4, 8 and 16 trajectory steps are approximately $5.35\times10^{-7}$, $3.60\times10^{-8}$ and $2.37\times10^{-9}$. This tests both channels of the orbit integral. It does not give a truncation bound for the curved evolution.
