# A numerical continuation after release

The [checker](check_prepared.py) supplies the [seven-term preparation](MOMENTS.md) with its nonzero oscillator pairs to the [conserved-variable evolution](SECOND.md) on all three grids for the single-pattern initial geometry. At $c=1,H=0$ the preparation has $E=0.00012236965$ and $Q=0.00024763035$ to the precision shown. Each grid uses its own local values of $c,H$ to initialize the actual run. At $t=10^{-4}$ the Gaussian mean expansion and pole material expansion divided by $(10^{-4})^3$ are approximately $+6.26333\times10^{-5}$ and $-6.22300\times10^{-5}$. The first two Gaussian volume extrema near this time occur at ratios 0.98511645 and 1.01743314 to it. In this test the oscillator work is measured relative to a nonzero initial energy. Subtraction limits its precision. This numerical check concerns the single pattern and prescribed preparation only.

| Angular order | Steps | Gaussian rate / $10^{-12}$ | Pole rate / $10^{-12}$ | First minimum / $10^{-4}$ | Next maximum / $10^{-4}$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 32 | 0.00006263327556 | −0.00006223000905 | 0.985116447582 | 1.017433135696 |
| 12 | 64 | 0.00006263327548 | −0.00006223000902 | 0.985116447589 | 1.017433135682 |
| 16 | 128 | 0.00006263327547 | −0.00006223000921 | 0.985116447590 | 1.017433135681 |

The Gaussian rate is the logarithmic derivative of Gaussian slice volume divided by three. The pole rate is the logarithmic derivative of a material volume element divided by three. The minimum and maximum times refer to the Gaussian volume. Both rates are extremely small in these units. The largest difference between the final two dimensionless crossing times is below $2\times10^{-11}$. Each of the two rates agrees between those grids within $2\times10^{-7}$ relatively. The pole differences are nonmonotone. High precision agreement of these internal checks does not bound the modeling error. The test follows freely evolving matter after prescribing its earlier drive. A self-consistent solution of the earlier gravitational history remains open.
