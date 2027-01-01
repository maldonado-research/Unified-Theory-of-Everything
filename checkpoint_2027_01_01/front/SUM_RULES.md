# Two zeros forced by the field experiment

The [extrinsic-curvature experiment](GEOMETRIC.md) gives a particularly simple test of the predicted difference between two clouds. Subtract their responses, divide out the known propagation and launch factors, and multiply by squared lapse $x=X(y)$ at the launch radius. With $y=r^2$, call this profile $T(y)=x\Delta I(y)$.

For **every** regular matched pair in the class below,
$$
 \boxed{\int_0^{y_b} T(y)\,dy=\int_0^{y_b} yT(y)\,dy=0 .}                  \tag{1}
$$
Here $y_b=Y(Q)$ is the squared outer radius. Thus a continuous nonzero response must reverse sign at least twice **as the preparation moves**, even if its size is arbitrarily small. With at most one reversal, multiplication by a suitably signed constant or linear polynomial would make the integral strictly positive. These cancellations are exact tests of the whole calibrated profile. They do not constrain the number of oscillations in a single waveform. A sparse scan or a radius-dependent calibration drift can miss them.

## Summing the measured moments

Use [INVERSE](INVERSE.md) and take even velocity measures. The compact massive support allows the convergent sum
$$
 I=\sum_{j\ge0}(2j+1)m_j,\quad
 \sum_{j\ge0}(2j+1)C_j s^j=2(1-s)^{-3/2},\quad
 I(x,y)=\frac{2}{x}\int_x^Q\mathcal A P(t,y)\,dt .                       \tag{2}
$$
The middle equality follows by applying $2s\partial_s+1$ to $2(1-s)^{-1/2}$. Inserting $s=1-x/t$ cancels the entire factor $t^{-3/2}$ in the pressure kernel. This explains why even the higher velocities enter the geometric signal in such a simple combination.

The pressure formula also holds beyond finite polynomials. Assume bounded continuous $f(\sqrt q,J)$ up to the energy cutoff and a twice continuously differentiable extended pressure on the interior with regular endpoint limits as used below. For a proof, approximate $f/\sqrt q$ uniformly by polynomials on $1\le q\le Q$, $0\le J\le y_b(Q-1)$. Both $P$ and $I$ converge uniformly by the bounded momentum domain and the speed gap. Test the last equality of (2) against a smooth compact function of $y$ at fixed $x$ and move $\mathcal A$ to its formal adjoint. Passing to the limit proves equality of distributions, hence pointwise by regularity. This argument requires a common energy bound for the independent-variable extension.

## Necessity, sufficiency and the degree-two inverse

Put
$$
 R(y)=\int_{X(y)}^Q \Delta P(t,y)\,dt .
$$
At the lower limit $\Delta P=\Delta P_y=\Delta P_x=0$ by equality of stress. Thus differentiating twice gives no boundary terms and
$$
 T=2\mathcal A R=2(y^2R)'' .
$$
The value and first derivative of $y^2 R$ vanish at both ends by regularity at zero and the shrinking integral at $y_b$. Two integrations by parts give (1).

Conversely take **any smooth shape** $T$ vanishing for $y\ge b$, with $0<b<y_b$, satisfying (1). On the [finite sphere](../../checkpoint_2026_12_30/phase/SPHERE.md) every sufficiently small multiple of either sign is attainable. Indeed
$$
 R(y)=\tfrac12\int_0^1(1-t)T(yt)\,dt,\qquad H(y)=-R'''(y)/2
$$
gives a smooth $R$ supported in $[0,b]$ by (1), with
$R(y)=\int_y^b(y-s)^2H(s)\,ds$ there. Hence take
$$
 \Delta P(t,y)=(y-Y(t))^2 h(t),\qquad
 h(t)=Y'(t)H(Y(t)).
$$
This gives exactly the required $R$ by substitution, and preserves stress by the double zero. The Abel inverse and small-amplitude positivity argument in [INVERSE](INVERSE.md) apply equally when the changes reach the center. These formulas are forced for degree two. In particular **one geometric profile determines the full quadratic difference**. The integration formula for $R$ costs at most one quarter of the uniform absolute error in $T$. Differentiating it to recover $H$ can still amplify short-scale errors.

The argument adapts the [earlier tangential range proof](../../checkpoint_2026_12_30/phase/RANGE.md). The new input is (2) for the **exterior contrast** with fixed initial distributions to first order. Its weight $X$ differs from the earlier lapse division. For an explicit sharp example take $R=(b-y)_+^n$ for large integer $n$. Then $T/2=(b-y)^{n-2}[2b^2-4(n+1)by+(n+1)(n+2)y^2]$ on $0<y<b$. It has exactly two simple roots there. This example has finite edge regularity. Taking $n\ge12$ leaves enough derivatives for the degree-two Abel inverse and a $C^1$ distribution.

## Fixed numerical example

[geometry.csv](geometry.csv) uses the same two distributions as [the material comparison](NUMERICS.md). The geometric launch has $p=3$, $c=1$ and the last column is the coefficient of $U_\infty^3$ in $r\Delta\mathcal E$ per unit initial perturbation, suppressing the fixed angular tensor. It equals $-r_*x\Delta I/(32N_\infty^5)$. This follows by applying [the vacuum proof](VACUUM.md) to the subtracted master fields. The much larger common wave cancels in this mathematical difference. No finite-precision subtraction of two simulated curvature histories is claimed.

| $x$ | $\Delta I$ | Far tidal coefficient |
|---|---:|---:|
| 1.005 | $1.256\,10^{-11}$ | $-7.677\,10^{-15}$ |
| 1.025 | $-7.893\,10^{-12}$ | $1.106\,10^{-14}$ |
| 1.180 | $9.417\,10^{-19}$ | $-4.264\,10^{-21}$ |

[Generate the table](geometry.py) · [Test the sum, range and continuous integrals](check_range.py) · [Direct particle integration](check_particle.py)
