# What does a quiet bulk mean at a moving shell?

Gravity in the vacuum region carries data that cannot be read off from the instantaneous material density alone. The relevant comparisons distinguish a choice of initial wave, a boundary equation that holds throughout evolution, and a measurement of curvature made on the shell. Page references below count PDF pages.

## Initial data and the response they generate

- [Mukohyama](https://arxiv.org/pdf/hep-th/0104185v4), p. 9, Eqs. (46)–(49), decomposes a scalar gravitational solution into a free wave and a retarded integral in a reflection-symmetric model with pure anti-de Sitter (AdS) bulk and flat spatial sections. Setting the free wave to zero leaves a retarded integral over the source. Here the receiving shell is closed and its vacuum region can carry mass. The particular Green function and the explicit factors of $1/H$ in that representation would need separate treatment at a turn.
- [Cardoso, Hiramatsu, Koyama and Seahra](https://arxiv.org/pdf/0705.1685v1), pp. 8–9, Eqs. (49a,b) and Fig. 1, contrast zero master field on a null initial surface with data on a spacelike surface. The latter require a time derivative too. They explicitly discuss incompatibility of those particular preparations even though their late-time solutions can agree. Our interest is in early time derivatives, where that distinction is crucial.
- [Deffayet](https://arxiv.org/pdf/hep-th/0409302v2), pp. 11–12, explains how derivatives transverse to an initial characteristic are obtained by transport from its endpoint and why compatibility with Eq. (21) matters. The [shell characteristic equations](../scalar/MASTER.md) use their own boundary state and density constraint. They avoid assuming an adiabatic pressure relation during energy exchange.

One can see this distinction directly in Eq. (4) of the shell calculation. Write $p(s)=P_+(s,t_0)$ for the specified null derivative along the initial ray and let $C_w$ be the potential with its two redshift factors. The incident derivative evaluated later at the moving receiver is
$$
 P_+(s,s)=p(s)-\int_{t_0}^s C_w(s,t)
 \left(\frac{Y(t)}{g(a(t))}+\int_t^s P_+(\xi,t)\,d\xi\right)dt .
$$
Even for $p=0$ and $Y(t_0)=0$, holding $P_+(s,s)$ at zero would remove the displayed response to later boundary motion and propagation. This formula applies on the vacuum triangle. If the relevant ray intersects the donor, the [two-sided junctions](../return_wave/DONOR.md) supply data instead.

## Other ways of specifying the gravitational field

[Shtanov, Viznyuk and Sahni](https://arxiv.org/pdf/astro-ph/0701015v3), pp. 8–9, Eqs. (12), (16) and (17), consider prescribing zero projected Weyl anisotropic stress or tying its scalar potential to dark-radiation density. These are closure choices in an induced-gravity theory. In the present model the [spatial projection](../reach/LOCAL.md) includes a time derivative of shear even with isotropic matter. A conformally round spatial ansatz can still have nonzero trace-free spatial Ricci curvature. Neither a zero free wave nor zero shear by itself imposes a vanishing projected anisotropic stress throughout an evolution.

[Viznyuk, Shtanov and Sahni](https://arxiv.org/pdf/1310.8048v1), pp. 10 and 13, Eqs. (42)–(45), use regularity at the center of a flat four-ball bounded by a closed brane. For oscillatory modes of degree $n\ge2$ it removes the singular $Y_{n+1}$ radial Bessel branch, leaving amplitudes for the regular $J_{n+1}$ branch to be determined. Regularity at a center and absence of initial waves are different requirements. Here the [original launch geometry](../return_wave/GEOMETRY.md) excludes a return from the center by the first minimum.

[Nützi](https://arxiv.org/pdf/2612.09801v1), December 2026 preprint, pp. 1–2 and 7, Eqs. (1)–(2) and (16), obtains decay of linear perturbations of four-dimensional AdS with a rank-two condition on Weyl curvature at conformal infinity. The present material interface lies at finite radius in a five-dimensional bulk. It enforces Israel matching. Its initial wave data alone supply no analogous decay result.

## Which tidal tensor is measured?

[Munoz and Bruni](https://arxiv.org/pdf/2211.08133v2), pp. 5 and 7, Eqs. (1)–(2), (14) and (15), write the observer's electric and magnetic Weyl tensors using spatial geometry and extrinsic curvature. Their spatial extrinsic curvature is $K_{ij}=-L_{ij}$ in the [observer comparison](OBSERVER.md). If using their stress formula, the trace-free source $\kappa S_{ij}^{\rm TF}$ must be the trace-free spatial part of the induced Einstein tensor, including the bulk projection. Substituting just the material pressure would falsely give a zero initial electric field for the examples there.

[Ugail](https://arxiv.org/pdf/2608.06383v1), 2026 preprint, p. 3, Eq. (2), uses averages of squared electric and magnetic Weyl fields and explicitly warns that expansion to the fourth power becomes an unsuitable normalization near a bounce without a regulator. The paired examples here agree even in the unnormalized squares at each initial point. The signed double spatial divergence needed to predict the change of local expansion is additional information.

## Regional bounces already occur in other models

[Anabalón, Bramberger and Lehners](https://arxiv.org/pdf/1904.07285v1), pp. 11–12, Eq. (47) and Fig. 2, exhibit different numbers of local bounces according to position in exact Kerr–NUT–de Sitter cosmologies. They use the volume density of a constant-time slice. [Xue, Garfinkle, Pretorius and Steinhardt](https://arxiv.org/pdf/1308.3044v1), p. 37, report some regions collapsing while others bounce. [Brandenberger, Firouzjahi and Saremi](https://arxiv.org/pdf/0707.4181v2), p. 1, study normal displacements in a bouncing probe brane with no gravitational backreaction on the throat. The questions here concern predictability from initial data in a self-gravitating shell and the volume transported by its material. A short period of contraction leaves the ultimate fate of that region open.

## Search scope

The [search record](SOURCES.json) lists 19 targeted Firecrawl paper searches on 15 December 2026, six with date filters. The 190 ranked hits had 155 distinct primary identifiers. Different identifiers may refer to related versions. We retrieved and hashed 38 versioned PDFs and checked selected passages in the 11 used above. This is a targeted comparison. It cannot establish priority or certify the physical assumptions of the shell model.
