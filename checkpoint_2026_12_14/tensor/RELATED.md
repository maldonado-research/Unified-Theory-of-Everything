# What could a measurement of the tensor wave determine?

In the [black-hole response study][hrf], two scalar response laws have the same total reflected power but a suitable angular weight separates them. For the round shell there is a stronger ambiguity. Even the **pointwise intensity** of a quadrupole can be identical for geometrically distinct tensor fields. Preserving polarization resolves this ambiguity. The following tests assume ideal field measurements and known geometry.

## Two waves no weighting of intensity can separate

Identify the unit three-sphere with $SU(2)$. In a left-invariant orthonormal frame with $[e_i,e_j]=2\epsilon_{ijm}e_m$, the bi-invariant metric has $\nabla_{e_i}e_j=\epsilon_{ijm}e_m$ by the Koszul formula. For a symmetric matrix $S$ constant in this frame,
$$
(\nabla_i S)_{jk}=-\epsilon_{ijm}S_{mk}-\epsilon_{ikm}S_{jm},\qquad
\nabla^i S_{ik}=0,\qquad
\nabla^2 S=-6S+2\,\mathrm{tr}(S)I .
$$
Thus each trace-free choice is a transverse traceless (TT) harmonic with $\ell=2$ in the [bulk and shell equations](JUNCTION.md). Pointwise $\lVert\nabla S\rVert^2=6\lVert S\rVert^2$ for such a matrix, since the norm is constant. Consider
$$
A=\mathrm{diag}(1,-1,0)/\sqrt2,\qquad
B=\mathrm{diag}(1,1,-2)/\sqrt6 .
$$
Let $h$ be a common nonzero radial and temporal solution with admissible initial data. Both $hA$ and $hB$ obey the same linear equations. Their squared norms, squared angular gradient norms and the quadratic mode energies built from $h$ and its first derivatives agree. Any spatial weighting of these identical intensities keeps them equal. Yet their ranks differ wherever $h\ne0$. Even a rotation of the local frame cannot map one tensor to the other.

An ideal calibrated differential measurement $S_{11}-S_{22}$ reads $\sqrt2 h$ for the first and zero for the second. The result concerns the tensor amplitude in a specified orthonormal frame. It makes no assumption that a physical receiver measures that amplitude directly.

## Three sites suffice for the entire quadrupole at one instant

The right-invariant frame reverses the structure constants. It supplies a second five-dimensional space of TT harmonics. In a fixed orientation the curl $\epsilon_{ijk}\nabla_j S_{km}$ is $-3 S_{im}$ for left-invariant trace-free tensors and $+3 S_{im}$ for right-invariant ones. Hence the two spaces are independent and exhaust the ten-dimensional $\ell=2$ eigenspace by the [multiplicity formula](JUNCTION.md).

At fixed time and radius write the tensor in the left frame as
$$
Q(g)=L+O(g)R\,O(g)^t,\qquad O(g)=\operatorname{Ad}_{g^{-1}}\in SO(3),
$$
where $L,R$ are real symmetric trace-free matrices. Assume the signal is confined to $\ell=2$ and that each site supplies all five signed components in known frames. There are no derivative or time-series data in this count.

* **Any two sites leave ambiguity.** Absorb the first site's rotation in $R$. A null signal at both sites requires $L=-R$ and $O R O^t=R$ for the relative rotation. Every three-dimensional proper rotation has a unit fixed axis $n$. Taking $R=nn^t-I/3$ produces a nonzero field invisible to both sites.
* **Three suitably chosen sites give uniqueness.** Take the identity and quarter turns about two orthogonal axes, possible because the adjoint map covers $SO(3)$. Invariance under a quarter turn forces a symmetric trace-free matrix to be proportional to $nn^t-I/3$ for that axis. No nonzero matrix has this property for both axes. Thus the kernel is zero. Equivalently one solves a rank-ten linear system.

The [exact check](check_angular.py) evaluates the derivatives, polarization contractions and measurement matrices. In this example the ranks after one, two and three sites are 5, 9 and 10. A half turn as the second rotation gives rank 7.

There is also an exact conditioning bound. Use Frobenius norms on each tensor and sum their squares across sites. For the stated three rotations, the squared singular values are $1,1,2,3,3,3,3,4,5,5$. To reproduce them, represent a trace-free tensor by entries $(11,22,12,13,23)$ with metric $W$ having upper left block $\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$ and remaining block $2I_3$. If $M$ stacks the three maps $(L,R)\mapsto L+ORO^t$, compute the eigenvalues of $\mathrm{diag}(W,W)^{-1}M^t\mathrm{diag}(W,W,W)M$. In particular
$$
\|L\|^2+\|R\|^2\le\sum_{i=1}^3\|Q(g_i)\|^2\le5(\|L\|^2+\|R\|^2).
$$
Weighted least squares in these metrics amplifies additive errors in the three tensors by at most one in the combined coefficient norm. This is an absolute bound at the specified points and with exact calibration. It gives no inversion of the radial profile, no source identification and no separation from unknown higher harmonics.

## What the HDblast calculations supply

The [public project page](https://maldonado-research.github.io/HDblast/) and [archived page source][index] list several different experiments. They use different initial states and sources.

* [Tensor echo][te] already derives the [bulk propagation and junction conditions][eq]. In its normalization a mirrored receiver with inward normal $n$ has $nH_T=-3\Pi_w$. With no anisotropic stress the normal derivative of $H_T$ vanishes, whereas $\psi=r^{3/2}H_T$ satisfies $n\psi=-3(1+e)\psi/2$. The radial pulse alone does not create a classical linear tensor signal from zero data. The echo simulation adds donor stress.
* [Matching after the pulse][gr] allows power $P_r$ to return toward smaller radius and gives $\dot M=2a^4(1+e-H)P_r$. Setting $P_r=0$ gives constant mass, which permits the static bulk coordinates here. The [first-signal][signal], [compact source][source] and [wavefront ordering][over] tests use additional localized driving. The [front estimate][front] controls the retarded wave in a short angular strip using a Robin boundary energy. A [bound on freely prepared waves](ENERGY.md) has different data and scope.
* [Angular truncation][angular] illustrates why a low-order reconstruction cannot localize a general pulse. [Expansion after a turn][late] finds less than 0.213% radius growth in two returning-power histories. That number belongs to those histories and gives no bound on the duration of expansion in the oscillator model.

The [public source inventory](RELATED.json) records the revisions consulted. [AntiMatter][am] examines a source energy budget, [DMDE][dm] a weak-rate comparison and the [kinematic audit][ftl] a hypothetical two-observer signal rule. None of these supplies a tensor source or an empirical constraint on the detector assumed here.

[front]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_FRONT_DETECTION_20261214/energy.md
[signal]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_FIRST_SIGNAL_20261214/signal.md
[te]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_TENSOR_ECHO_20261212/README.md
[late]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_SHELL_SPECTRUM_20261214/afterturn.md
[angular]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_ANGULAR_RESOLUTION_20261214/README.md
[index]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/site/index.html
[eq]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_TENSOR_ECHO_20261212/equations.md
[source]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_COMPACT_PULSE_20261214/source.md
[gr]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_ECHO_GEOMETRY_20261213/gr.md
[over]: https://github.com/maldonado-research/HDblast/blob/5ed7cf793c06fdb22229beb7e59499dfdc96c535/research/HDBLAST_COMPACT_PULSE_20261214/order.md
[hrf]: https://github.com/maldonado-research/black-holes-hrf/blob/e5961d73871c9f17437cc6cc73b5a78dfea0d7c1/research/causal/ANGULAR.md
[am]: https://github.com/maldonado-research/AntiMatter/blob/69c01f5e3fb6567933383cbaca8b1760371c34d8/README.md
[dm]: https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/README.md
[ftl]: https://github.com/maldonado-research/faster-than-light/blob/65c0e6b0ac60f20e43e3992584d73d27d77b13c3/README.md
