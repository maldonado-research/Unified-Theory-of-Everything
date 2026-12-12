# Which way does the bulk mass change?

Six Firecrawl paper searches on 12 December 2026 returned 64 hits across 48 distinct identifiers. The [search ledger](SOURCES.json) includes the queries, ranked records and eight selected PDF checks. Equation numbers refer to the linked arXiv versions. These sources test the equations and interpretation of radial energy exchange. They provide no measurement of the proposed wall or its return flux.

## Follow the direction of the rays

Use the wall proper time, AdS length one and two identical interior regions. Here $a$ is the wall radius, $H=\dot a/a$, $\sigma$ the tension, $e=\rho/\sigma$ and $p$ the matter pressure divided by $\sigma$. Set $\kappa_5^2\sigma=6$. Write $\mu$ for the local mass parameter and $f=1+r^2-\mu/r^2$. In the wall model, $j^2$ is the power density arriving at the wall from smaller radii. The amplitude $h$ enters from the internal reservoir and the model sends $-h$ into the bulk, so $h^2$ is the power density leaving the wall toward smaller radii. Both powers are summed over the two sides and divided by $\sigma$.

| Single radial stream | Null coordinate and metric cross term | Wall source | Mass change along wall |
| --- | --- | --- | --- |
| Emission by the wall toward the interior | Advanced $V$, $+2\,dV\,dr$ | $-h^2$ | $+2a^4(1+e-H)h^2$ |
| Radiation from the interior reaching the wall | Retarded $U$, $-2\,dU\,dr$ | $+j^2$ | $-2a^4(1+e+H)j^2$ |

[Langlois, Sorbo and Rodríguez-Martínez](https://arxiv.org/pdf/hep-th/0206146v1), Eqs. (4)–(10), use advanced time for emission into two interior copies. Their flux is per side. [Gergely and Keresztes](https://arxiv.org/pdf/hep-th/0601217v1), Eqs. (1)–(4), (7) and (11), check the opposite sign for radiation from an interior black hole. Their retarded coordinate is called $v$ and their mass parameter obeys $\mu=2m$. We use their one-side metric and flux relation only. Outside the horizon on the positive junction branch, $\sqrt{f(a)+\dot a^2}=a(1+e)$, so the respective time derivatives are $\dot V=1/[a(1+e-H)]$ and $\dot U=1/[a(1+e+H)]$.

## What survives when the streams overlap?

[Minamitsuji and Sasaki](https://arxiv.org/pdf/gr-qc/0312109v3), Eqs. (2.12)–(2.14), (2.35) and (2.37), give the local mass and its evolution in double-null coordinates. For radial null dust with $T_{UV}=0$ after removing the cosmological constant, take $j^2=2T_{UU}\dot U^2/\sigma$ and $h^2=2T_{VV}\dot V^2/\sigma$. Substitution gives

$$
\dot e+3H(e+p)=j^2-h^2,\qquad
\dot\mu=2a^4\left[(1+e)(h^2-j^2)-H(j^2+h^2)\right].
$$

These are local equations. Null dust determines squared amplitudes and supplies no sign or phase for the wall drive. The single-stream formulas for the clocks do not fix a common coordinate system in the overlap. The paper specializes to a single stream in §III. The general identities require solving for the incident stress if the interior sends radiation back.

**Normalization check.** In the linked v3 PDF, Eq. (2.34) prints $\kappa_5^4/18$ multiplying $2\sigma\rho+\rho^2$. Multiplying Eqs. (2.32) and (2.33) and using (2.25) instead gives $(D r)^2/a^2=\kappa_5^4(\rho+\sigma)^2/36-H^2$ at the wall, where $(D r)^2$ is the squared norm of the areal-radius gradient. The matter coefficient is therefore $\kappa_5^4/36$, in agreement with Eq. (2) of Langlois et al. For unit positive spatial curvature the constraint reads $H^2+a^{-2}=e(2+e)+\mu/a^4$.

[Maeda and Nozawa](https://arxiv.org/pdf/0709.1199v4), Eqs. (2.7)–(2.10) and (2.18)–(2.20), give a separate sign check. In five-dimensional Einstein gravity with $\alpha=0$ and $\Lambda=-6$, their mass is $3\,{\rm Vol}(S^3)\mu/(2\kappa_5^2)$. In an untrapped region with $r_{,U}<0<r_{,V}$, positive radial streams imply $\mu_{,V}\ge0$ and $\mu_{,U}\le0$.

## Energy balance and pressure differ

If $j^2=h^2$, the wall has zero net transfer while $\dot\mu=-4a^4Hj^2$. The pressure term has opposite effects during contraction and expansion. [Langlois and Sorbo](https://arxiv.org/pdf/hep-th/0306281v2), Eqs. (11), (13) and (74)–(76), separate the normal energy flux from transverse pressure. Their returning graviton population illustrates how reflection can change pressure even at zero net transfer. Their nonradial graviton trajectories give no return time for this wall. Minamitsuji and Sasaki, Eqs. (2.44)–(2.45), also explain why $\mu/a^4$ alone does not determine the bulk contribution to pressure. Adding this mass term again as wall radiation would double count energy. Actual deposition and thermalization need their own transfer laws.

## Limits of the comparisons

- [Keresztes, Képíró and Gergely](https://arxiv.org/pdf/hep-th/0603223v1), end of §I and Eqs. (8)–(11), explicitly omit reflection. Their transmission parameter sends energy across the wall into a different region. It does not model an echo crossing the original incident stream.
- [Moschidis](https://arxiv.org/pdf/1704.08685v1), Eqs. (2.38)–(2.43) and (2.48)–(2.51), evolves both dust streams in one double-null geometry. The example is four-dimensional. Its $r^2$ area factors must change to $r^3$ for radial transport in five dimensions.
- [Sherpa et al.](https://arxiv.org/pdf/2608.22855v1), August 2026 preprint, Eqs. (8)–(10), study a charged AdS shell with a charge-dependent $a^{-6}$ term. Neutral null exchange supplies no such charge. Their bounce conditions cannot be carried over here.
