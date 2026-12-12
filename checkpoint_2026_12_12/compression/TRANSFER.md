# Can a different initial state make the transfer continuous?

**GitHub supplement to the [compression edition](https://doi.org/10.5281/zenodo.25115404) · 12 December 2026**

The [comparison](TESTS.md) changed the material law abruptly. A choice among seven states gave different outcomes. Could some other state avoid a jump in both pressure and scalar force? The energy budget gives a test over **all** choices of the three response variables. The test fails at every sampled transfer, including when we relax the requirement to keep the internal memory.

## What has to match

Compare the old outgoing solution and the [replacement](RESPONSE.md) at the same $a,H,\mu,\phi,u,r$. There is no incident flux on either side. At $t=0$ use the *right limit* of the old solution just after illumination. Keep the potential and the normalization of the scalar force unchanged. Matching $p$ and $F$ would then keep both $\dot H$ and $\dot u$ continuous. The equations permit finite jumps in these derivatives. We are testing an additional requirement for a smooth transition.

For every admissible $x$, the storage bound is $|x|^2\le 2r$. Put $P=p-r/3$. The new outputs are $P=-fh\cdot x$ and $F=-fq\cdot x$, where $q=(b,0,1)^T$, $b=B'(\phi)$ and $f=\epsilon\sqrt r/N$. The [normalization](RESPONSE.md) gives $N\ge |h|$ and $N\ge\delta$. Thus even allowing the memory to change arbitrarily,

$$
\frac{|P|}{r}\le \sqrt 2\,\epsilon,\qquad
\frac{|F|}{r}\le \frac{\sqrt 2\,\epsilon}{\delta}\sqrt{1+b^2}.
$$

There is a stronger joint test. Cauchy–Schwarz and $|h|^2+\delta^2\le N^2$ give

$$
P^2+\frac{\delta^2 F^2}{1+b^2}\le f^2 |x|^2(|h|^2+\delta^2)
\le \epsilon^2 r |x|^2 .
$$

In particular a match requires

$$
\boxed{\chi=\frac{P_{\rm old}^2+\delta^2 F_{\rm old}^2/(1+b^2)}
{2\epsilon^2 r^2}\le \frac{|x|^2}{2r}\le 1.}\tag{1}
$$

This is a necessary condition even if the new material could choose its memory freely. The smallest observed $\chi$ was 9.208 for the immediate inputs and 25.932 for the delayed ones. The formula can be checked from the output as 512 times the square of the third column plus the eighth column. These numbers use $\epsilon=1/32$ and $\delta=10^{-3}$. They are model choices. Decreasing $\epsilon$ makes both bounds stricter.

- **At the end of illumination**, all 17 original scalar forces exceed the force cap. The smallest ratio of force magnitude to cap is about 3.00. This compares the entire force including the earlier friction term. Six old pressures also exceed the allowed deviation from $r/3$ in magnitude.
- **At the six delayed inputs**, the old signed $P/r$ ranges from 0.2229 to 0.2597, above the upper limit 0.04420. This exclusion works at any positive $\delta$ with $\epsilon\le1/32$. Each input underlies 14 tests because both interactions still coincide and the seven response states are assigned afterward.

For the delayed transfers the acceleration has a known ordering. With total density $e=V+u^2/2+r$,

$$
\dot H_{\rm new}-\dot H_{\rm old}
=3(1+e)(p_{\rm old}-p_{\rm new})
\ge 3(1+e)(P_{\rm old}-\sqrt 2\,\epsilon r).
$$

The smallest sampled lower bound is about $1.91\times 10^{-4}$ in model units. This concerns the instant of transfer only. It does not predict the later sign of $H$.

## How far outside the budget?

With the old memory held fixed as in the comparison, let $U=f(h,q)^T$ with rows $fh^T$ and $fq^T$, and let $y=(-P_{\rm old},-F_{\rm old})^T$. When $U$ has full row rank, the smallest possible stored fraction for $Ux=y$ is

$$
\eta=\min_{Ux=y}\frac{|x|^2}{2r}
=\frac{y^T(UU^T)^{-1}y}{2r}.
$$

Indeed $x_*=U^T(UU^T)^{-1}y$ solves the equation, and any other solution differs by a vector perpendicular to $x_*$. A match exists exactly when $\eta\le 1$. With deficient rank one must first check the range of $U$ and use the minimum-norm solution there. All 23 sampled matrices have full row rank.

| Input time | Center $\eta$ | Offset $\eta$ |
|---|---:|---:|
| 0 | 2173.22 | 1857.61 |
| 1 | 85.49 | 75.89 |
| 2 | 86.17 | 80.87 |
| 2.5 | 88.59 | 84.53 |

Across all 17 immediate inputs the joint cost ranges from 248.73 to 2531.06. Eight pressures fail even the pressure-only fixed-memory test. These ratios compare a formal minimum norm to the budget at **fixed** $r$. Adding that much matter would also change $f$, the stress and the geometry. The ratios are not estimates of how much external energy to inject.

## Reproduce and interpret

Run `python -B transfer.py` here in the [pinned environment](../../requirements.txt). The [script](transfer.py) uses the earlier DOP853 trajectory and a least-squares fit. It compares against a separate Radau evolution with comoving energies, pressure inferred from $\dot H$, and a two-by-two Gram solve. The [output](TRANSFER.txt) gives the signed pressure deviation divided by $r$, force-only and joint costs, the signed excess above the pressure bound multiplied by $3(1+e)$, pressure-only cost, the squared force-to-cap ratio allowing memory resets, and maximum relative disagreement. The maximum observed relative difference was below $10^{-9}$ over the 23 inputs. Negative excess gives no exclusion from that bound. Tests use floating-point agreement without certified error intervals.

This rules out an instantaneous match at the sampled inputs under the specified energy and coupling assumptions. A gradual change could alter $r,\phi,u$ before the replacement takes over. A direct drive could populate the new material from the start. Either proposal would need its own stress, energy balance and propagation test. The calculation says nothing about the necessity of a discontinuity in other physical theories.

Ricardo Maldonado research program. AI-assisted analysis and reproduction checks.
