# Approximate oscillator matching

Use the same quiet histories, mixture, lag $x$, duration at most 5.5, mismatch $h$, integral $I$ and remainder bound $M$ as [the exact test](REACH.md). For the degree 20 example at $\varepsilon=1/220$, keep the same ratio $r=\exp[(\varepsilon+C)/4]$ of material clock factors, scalar value and proper velocity, normal material velocity, constant scalar across the slice and zero expansion. Allow the terminal pairs $W_j=(Y_j,p_j)$ to differ from the reference. Keeping the same material energy density as well would require the sum of comoving energies to remain fixed.

Under $I\le1$ and $M\le10$, across all the [allowed finite mixtures](../../checkpoint_2026_12_14/net/SPECTRA.md),
$$
 \boxed{\left(\sum_{\rm all\ pairs} |\Delta W_j|^2\right)^{1/2}>5\times10^{-11}.}
$$
This assumes a much smoother drive at the event than the exact test. It places no direct lower bound on observable stress.

For the proof first assume $|h'(0)|\le0.0004$. If the displayed norm were at most $5\times10^{-11}$ then $|\Delta Z|\le\sqrt{101}(5\times10^{-11})$ by Cauchy–Schwarz and the sum of squared couplings. Thus this derivative assumption would follow, since
$$
 |h'(0)|\le g c_b^2(e^\varepsilon-1)(0.008+0.01631)
       +g^2 c_b^{-2}r^{-2}|\Delta Z|<0.0004 .
$$
Use $e^\varepsilon-1<1/219$ and $c_b>0.966$.

## Lower sensitivity to independent errors

For each group set $p=\pi/T$, $K=4096$, $q=0.00047$, $a=0.01$. Take
$$
 P(x)=\cos(px)\left[\frac{\sin(Kpx)}{K\sin(px)}\right]^8.
$$
The bracket squared is a normalized squared geometric sum in $e^{2ipx}$. Hence the full filter has nonnegative cosine coefficients summing to one, supported on odd multiples through $[8(K-1)+1]p$. For $0\le x\le5.5$ use $\sin(px)\ge0.521\min(x,a)$ by reflection and the small-angle estimate. Thus $|P|\le A=\min(1,q/\min(x,a))^8$. On $[0,q]$ the squared bracket is at least $1-(K^2-1)(px)^2/3$ by expansion of the geometric sum. Since $P\ge0$ up to $a$,
$$
 \int_0^a P\,dx\ge0.999q\int_0^1(1-0.341s^2)^4\,ds>0.66q .
$$
Use the same frequency replacements as in [the exact test](REACH.md). We obtain $|\widetilde P-P|\le0.002 A$. The integrals of $A,xA,x^2 A$ through $a$ are bounded by $8q/7,2q^2/3,8q^3/15$. Thus $\int_0^a\widetilde P\,dx>0.65q$. Since $h(0)>2\times10^{-6}$,
$$
 \int_0^{5.5}h\widetilde P\,dx>
 2\times10^{-6}(0.65q)-1.002[0.0004(2q^2/3)+5(8q^3/15)+(q/a)^8]>2.4\times10^{-10}.
$$

## Bound the coefficients directly

Use real cosine and sine coefficient vectors $b_\nu$ with phase origin at $x=5.5$. Let $S=\sum|b_\nu|$, initially one. Moving $\omega$ to $\widetilde\omega$ multiplies each other vector by $1+d_\nu$ with
$$
 d_\nu=\frac{\omega^2-\widetilde\omega^2}{\widetilde\omega^2-\nu^2}.
$$
Preserving the filter value and first derivative at $5.5$ gives the new vector
$$
 \operatorname{diag}(1,\omega/\widetilde\omega)b_\omega
 -\sum_{\nu\ne\omega} d_\nu\operatorname{diag}(1,\nu/\widetilde\omega)b_\nu.
$$
Frequencies remain separated by more than one. Thus $|d_\nu|\max(1,\nu/\widetilde\omega)\le|\omega^2-\widetilde\omega^2|/(\widetilde\omega|\widetilde\omega-\nu|)<2.001\times10^{-8}$. Also $|\omega/\widetilde\omega-1|<2\times10^{-8}$. The sum of lengths of vector changes in each step is at most $4.002\times10^{-8}S$. After all replacements $S<1.002$ and total vector change is below 0.002.

Before shifting, orthogonality on $[0,T]$ and symmetry of $P^2$ give
$$
 \sum|b_\nu|^2=\frac4T\int_0^{T/2}|P|^2dx
 \le\frac4T[16q/15+(T/2)(q/a)^{16}]<0.019^2 .
$$
The Euclidean coefficient norm after shifting is below 0.021. The complex moment at each frequency has magnitude $|\Delta W_j|/|\lambda_j|$. For group fraction $\alpha$ the first 16,384 couplings have magnitudes above $0.0047\sqrt\alpha$. Cauchy–Schwarz therefore gives a norm of the pair differences in this group above $(2.4\times10^{-10})(0.0047)\sqrt\alpha/0.021$. Square and sum over the groups. This contradicts the assumed small norm.

Under the derivative assumption the bound on $S$ also implies a maximum individual discrepancy above $10^{-12}\sqrt\alpha$ per group. For a single group of 16,384 pairs the derivative assumption again follows by contradiction, since if all discrepancies were at most $10^{-12}$ then $|\Delta Z|\le\sqrt{101\cdot16384}\,10^{-12}$.
