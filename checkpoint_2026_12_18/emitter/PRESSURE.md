# Which stresses must the source supply?

Here we compute the time cutoff commutator including energy flux and shear. Divide the formulas by $\kappa_5^2$ to obtain the matter stress. In the numerical illustration we use $\kappa_5^2=1$.

## Static split

On the [core background](ACTION.md) write $h$ for the auxiliary vacuum field. Its spatial part is $m_{ij}$ and its shift is $d_i=h_{Ti}$. In this section $q$ denotes the time switch. Set $n=N^{-1}\partial_T$, write $D$ for the spatial connection and $\gamma$ for the spatial metric. Define
$$
 P=\frac{m-\gamma\,{\rm tr}_\gamma m}{2N^2},\qquad
 Q_{ij}=2\partial_T P_{ij}-
 \frac{D_{(i}d_{j)}-\gamma_{ij}D^k d_k}{N^2}.
$$
The commutator $\mathcal S=\delta(G-6g)[qh]-q\,\delta(G-6g)[h]$ has components
$$
 \mathcal S_{nn}=0,\qquad
 \mathcal S_{ni}=q' D^j(N P_{ij}),\qquad
 \mathcal S_{ij}=q''P_{ij}+q'Q_{ij}.
$$
Indeed use extrinsic curvature with variation $K_{ij}=(\partial_T m_{ij}-2D_{(i}d_{j)})/(2N)$. The background curvature of the time slices in this extrinsic sense vanishes. Thus the Hamiltonian constraint has no linear velocity term. The momentum constraint takes the divergence of $K-\gamma\,{\rm tr}K$ and the spatial equation contains $N^{-1}\partial_T(K-\gamma\,{\rm tr}K)$ plus terms with no time derivatives. Replacing $h$ by $qh$ gives the three formulas. Lapse perturbations drop out of this commutator. The subtracted term vanishes for a vacuum $h$. Linearized Bianchi then ensures conservation.

## Explicit scalar mode

Let $x=\arctan r$, $m=\ell(\ell+2)-3$ (now a scalar), $J=1/(2rm)$, $a=3f/(2r)$ and $W=f(r^2-m)/(2r^2)$. Use a real scalar harmonic $Y$ on the unit three-sphere. In the [longitudinal gauge](../../checkpoint_2026_12_15/scalar/MASTER.md) set $O=m r^{3/2}\Phi$. Then
$$
 O_{TT}=O_{xx}-2aO_x+2WO,\quad
 F=J\left[\left(\frac m{3r^2}-1\right)O+O_x/r\right],\quad
 C=-F/2+\frac J f[O_{xx}-(a+r)O_x+WO].
$$
The spatial perturbation is $2{\rm diag}(C,F,F,F)Y$ in a radial orthonormal frame and the radial shift $d_{\hat r}=h_{T\hat r}$ is $2J(O_{Tx}-rO_T)Y/N$. Let $I$ denote an orthonormal angular direction and $\nabla_I Y$ the gradient on the **unit** sphere. Suppress $Y$ on the diagonals and time-radial component, and suppress $\nabla_IY$ on mixed angular entries. The five independent coefficients of $\mathcal S$ are
$$
 \begin{aligned}
 rr &: A q''+R q', & A&=-3F/f, & R&=-2Jm O_T/(f r^2),\\
 II &: B q''+H q', & B&=-(C+2F)/f, & H&=2J(O_{Tx}/r-O_T)/f^2,\\
 rI &: M q', && & M&=-J(O_{Tx}-rO_T)/(r N^3),\\
 nr &: U q', && & U&=-J(m+3)(O_x-rO)/(f r^2),\\
 nI &: V q', && & V&=NB/r .
 \end{aligned}
$$
There is no sum on $II$. In particular no third derivatives remain in all five coefficients of $q'$. For $\int Y^2d\Omega=1$, the integrated squared Frobenius norm weights these entries by $1,3,2(m+3),2,2(m+3)$ respectively.

The [symbolic check](check_pressure.py) derives the entries and substitutes them into $D^i(N^2\mathcal S_{ni})=0$ and $\partial_T\mathcal S_{ni}=D^j(N\mathcal S_{ij})$. Omitting mixed spatial shear violates the latter equation for general data. The [clock calculation](NUMERICS.md) uses every entry.
