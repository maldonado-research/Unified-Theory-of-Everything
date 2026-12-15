# How much bandwidth does the incoming wave need?

The [HDblast contact model][contact] asks how fast a single coupling can occupy distinct pair states in a finite frequency band. There the rank and time dependence of the coupled directions matter. [Changing relative signs alone][sign] can change production even at fixed coupling magnitudes. This suggests specifying the source's allowed signals before solving for its required amplitude. The shell has a different equation. The following calculation uses no quantum population bound.

## A test with four samples

Use the fixed harmonic, finite reservoir, clamped trigger and early interval $[0,T]$ of the [approximation estimates](../causal/SMOOTH.md). On the initial ray let $f_*$ be the profile required for cancellation. It has a second derivative jump $J>0$ at $t_b$ inside the interval. As a conditional source restriction take real traces of the form
$$
 f(t)=\int_{-\Omega}^{\Omega}e^{i\omega t}\,d\mu(\omega),\qquad
 \|\mu\|_{\rm TV}\le B .
$$
Here $t$ is the ray label in receiver proper time. For finitely many tones the budget is the sum of absolute complex amplitudes after grouping equal frequencies. It has no established interpretation as energy. A cutoff at the source may change under propagation and clock conversion.

Let $D_h$ use weights $(-1,3,-3,1)$ on $t_b+ih$ for $i=-1,0,1,2$, all inside the interval. If $\|f-f_*\|_\infty\le\delta$ and $\Omega h\le\pi$ then
$$
 |D_h f_*|\le 8\delta+8B\sin^3(\Omega h/2),\qquad
 D_h f_*=Jh^2/2+O(h^3).
$$
The first claim follows by applying the difference to each tone. The second follows by subtracting the common quadratic Taylor polynomial from the left and retaining $J(t-t_b)_+^2/2$. At fixed positive bandwidth, choosing $h^2=32\delta/J$ shows that the required $B$ grows at least as $\delta^{-1/2}$ as the allowed **trace** error shrinks.

## Sharp power for the expansion residual

At a sufficiently large **fixed** $B$, let $r_\Omega$ be the infimum of the maximum absolute expansion rate contrast on $[0,T]$ over the traces above satisfying the same initial corner data. For large bandwidth,
$$
  c\,\Omega^{-3}\le r_\Omega\le C\,\Omega^{-3}
$$
for positive constants depending on the fixed model and interval. This is stronger than simply inserting $\|f'''\|_\infty\le B\Omega^3$ in the derivative estimate, which would give only a lower bound of order $\Omega^{-9}$.

**Lower bound.** Use primitives $F,F_*$ vanishing at zero. Extend $f_*$ smoothly past each endpoint with compact support, keeping the interior join. Choose a real even rapidly decaying function $\phi$ with $\phi(0)=1$ and smooth Fourier transform supported in $2<|\xi|<3$. For example normalize the inverse transform of an even nonnegative bump there. Set $q=\phi^{(4)}$. Consider
$$
 L_\Omega(F)=\int_{\mathbb R} q(x) F(t_b+x/\Omega)\,dx .
$$
This vanishes on $F$ by integration by parts and the frequency gap, including the zero frequency case. For each nonzero frequency the primitive is a constant plus a tone and for zero frequency it is linear. Interchanging integrals is valid since the primitive of each tone has absolute value at most $|t|$.

The corresponding integral for $F_*$ is $J/(6\Omega^3)$ times $\int_0^\infty q(x)x^3 dx=6\phi(0)=6$, plus $O(\Omega^{-4})$. Indeed, the common cubic Taylor polynomial contributes zero and the one-sided remainder is fourth order. Outside $[0,T]$ both primitives grow at most linearly with a uniform constant, so restricting the integrals to $0\le t_b+x/\Omega\le T$ costs less than any inverse power of $\Omega$. Thus
$$
 \|q\|_1 \|F-F_*\|_{\infty,[0,T]} \ge J/\Omega^3+O(\Omega^{-4}).
$$
The [first continuity estimate](../causal/SMOOTH.md) bounds this primitive error by a fixed multiple of the maximum rate contrast.

**Upper bound.** Take a real even smooth frequency cutoff equal to one near zero, between zero and one, supported in $[-1,1]$. Its inverse Fourier transform $K$ has unit integral and vanishing first and second moments. Use $f_\Omega=\Omega K(\Omega\,\cdot)*f_*$. With the extension above, $f_*'''$ is a finite measure consisting of an integrable function and the jump atom. The integral Taylor remainder gives
$$
 \|f_\Omega-f_*\|_1
 \le \frac{\|f_*'''\|_{\rm TV}}{6\Omega^3}\int |x|^3 |K(x)|\,dx .
$$
This follows by integrating the absolute third-order remainder of each translate over the whole line, first for a smooth regularization and then passing to the limit. The spectrum has total variation at most $\|\widehat f_*\|_1/(2\pi)$, finite by two integrations by parts. At the initial corner the convolution errors in value and slope decay faster than every inverse power by smoothness there, the vanishing higher moments and rapid decay of $K$. Restore both exactly by adding a constant and a sine of fixed unit angular frequency with the required small coefficients. This uses arbitrarily little extra budget at large $\Omega$. The [second continuity estimate](../causal/SMOOTH.md) now gives the upper bound for any fixed $B$ strictly above the stated spectral norm.

## Extension with fixed bandwidth and variable amplitude

For any fixed $\Omega>0$, define $B_{\min}(\epsilon)$ as the infimum of spectral budgets allowing peak rate error at most $\epsilon$. In fixed model units, for all sufficiently small $\epsilon>0$ there are constants $c_0,C_0>0$ such that
$$
 c_0\epsilon^{-1/3}\log(1/\epsilon)
 \le\log B_{\min}(\epsilon)
 \le C_0\epsilon^{-1/3}\log(1/\epsilon).
$$
Thus an arbitrarily narrow positive band allows arbitrarily accurate approximation over the finite interval if amplitudes elsewhere are unrestricted. The required spectral budget grows faster than every power of the inverse error.

**Necessity.** Let $0<d<\min(t_b,T-t_b)$. For a polynomial $P$ of degree at most $n$, the function $P(t_b+d\sin(x/n))$ is a sum of tones with frequencies in $[-1,1]$. Its integral against the same $q(x)$ vanishes. Replacing $P$ with $F_*$ gives $Jd^3/n^3+O(n^{-4})$ by the cubic calculation above. Indeed the one-sided cubic coefficient jump is multiplied by $d^3$ under this substitution and the rest away from zero costs less than any inverse power of $n$. Hence
$$
 \|F_*-P\|_{\infty,[0,T]}\ge c_1/n^3
$$
for some $c_1>0$ and all large $n$. For the primitive $F$ of a permitted trace, integrate its degree-$(n-1)$ trace Taylor polynomial at zero to obtain such a $P$. The derivative bound $\|f^{(n)}\|_\infty\le B\Omega^n$ and the first continuity estimate give
$$
 c_1/n^3 \le A\epsilon+B\Omega^n T^{n+1}/(n+1)! .
$$
Choose $n=\lfloor(c_1/(2A\epsilon))^{1/3}\rfloor$. The factorial implies the stated lower bound by Stirling's formula.

**Sufficiency.** First take the corrected upper construction at large auxiliary bandwidth $\Lambda$, calling its result $g$. Its budget is at most a constant $B_0$ independent of $\Lambda$. Take its degree-$n$ Taylor polynomial $P_n$ at zero for $n=\lceil a\Lambda\rceil$, $a>2eT$ where $e$ is Euler's number. On $[-T,T]$ the error is at most $B_0(\Lambda T)^{n+1}/(n+1)!$, exponentially small. Set $\eta=\Lambda^{-2}$ and use
$$
 f(t)=P_n(\sin(\eta t)/\eta).
$$
The initial value and slope are exact. Since $\|g'\|_\infty\le B_0\Lambda$ and $|\sin(\eta t)/\eta-t|\le \eta^2 T^3/6$, the extra uniform trace error is $O(\Lambda^{-3})$. The forward continuity estimate keeps the peak rate error of this order. All frequencies are at most $n\eta<\Omega$ for large $\Lambda$. The spectral norm of each power of sine is at most one by convolution. The budget of the construction is therefore at most
$$
 B_0\sum_{k=0}^{n}(\Lambda/\eta)^k/k! \le B_0(n+1)\Lambda^{3n}.
$$
Taking $\Lambda$ a sufficiently large constant times $\epsilon^{-1/3}$ proves the other bound. Large spectral amplitudes can invalidate a global linear model. These are bounds on the mathematical trace class, with no conversion to emitted gravitational energy.

**Causality matters.** A globally bandlimited trace with finite $B$ extends to an entire function, so strict silence on any open earlier interval in the same coordinate forces it to vanish everywhere. The upper construction allows a prepared signal with an earlier history. It does not solve a causal emission problem. The power law uses the specified trigger join and does not transfer unchanged to a [smoothed trigger](../causal/GATE.md).

[The checker](check_bandwidth.py) verifies the four-sample formula and tests a concrete filter $\phi(x)=\cos(2x)(\sin(x/16)/(x/16))^{12}$. Its spectrum lies within $12/16$ of $\pm 2$ by convolution of uniform densities. This example has algebraic tails sufficient for the displayed cubic test. The proof above uses a smooth spectral bump. Additional numerical checks test the sine substitution on the cubic join and on three single tones. They illustrate parts of the estimates without certifying the asymptotic bounds or the physical availability of a source.

## Public records sampled

The [metadata inventory](INVENTORY.json) covers 200 distinct Zenodo versions under nine concepts for the exact creator name. The ORCID agrees on 190. The ten name-only records remain unattributed. We compared all version identifiers with the [earlier inventory](../causal/INVENTORY.json) and reviewed selected scientific texts. Three versions were added, covering [ordered production](https://doi.org/10.5281/zenodo.25243579), [the incoming wave](https://doi.org/10.5281/zenodo.25244238) and [finite-time coupling](https://doi.org/10.5281/zenodo.25245465).

We checked both project pages and compared seven main branches. HDblast and Unified Theory advanced. The other five were unchanged. The HDblast [particle sharing study](https://github.com/maldonado-research/HDblast/blob/f6a36f178df5d0705755c448b199c3a056e80a5c/research/HDBLAST_WINDOW_20261215/README.md) already appeared on GitHub. Its linked Zenodo identifier 25247511 was absent from this search snapshot. That study compares production with one and many donors. Its conclusions about quantum statistics are specific to the stated particle models.

[contact]: https://github.com/maldonado-research/HDblast/blob/f6a36f178df5d0705755c448b199c3a056e80a5c/research/HDBLAST_DELAY_20261215/bound.md
[sign]: https://github.com/maldonado-research/HDblast/blob/f6a36f178df5d0705755c448b199c3a056e80a5c/research/HDBLAST_SHARED_20261215/shell.md
