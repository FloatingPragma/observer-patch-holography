# Can the ordinary lines calibrate the small charging energy?

**The 44 higher frequencies predict a lowest frequency between $3.926801$ and $3.926896$ in units of $10^{-23}$ radians per comparison.** This is a local inverse test on the 45-site [charging apparatus](charged_edge.py). The prediction uses no measured low frequency. It requires the parked-relative electric terms to stay fixed when the contacts open. A control below shows what fails without that premise.

## One source and three settings

Use fresh replicas on `20261203-electric-seams-v1/level4`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. Use the same strict source at 2661–2663, retaining both collars and correcting either sharp order. The guide ends at 1329. The stock at 2682 stays in custody and 2685 supplies the mobile lower. On the parked word 2661–2669 independently offers a vacancy and neutral upper with zero link field. Its isolated exchange gives a signed frequency from position difference and current quadratures. Compare equal continuing record counts with 2661 under c3.

For each charged comparison the controller coherently chooses between staying parked and loading a sharp site. Transpose the lower from 2685 through 2682 to 2661, then advance to the site. Reverse after release. Include one c4 step per exchange or matched wait. The [replay](edge_gain.py) accumulates both pulse phases and checks restoration. The reference returns with certainty. Recombining the control gives a signed mean equal to the real or imaginary part of the complete return amplitude, including the pulse phase. Unreturned words contribute zero mean and remain in the denominator. The measured zero-delay angle removes the common intercept.

Use the generator in radians per comparison above storage, with $b_i=e_i-e_{i+1}$,

$$
G=\operatorname{diag}(V)+\sum_{\rm active}J_i b_i b_i^T/6.
$$

1. Close all mobile exchanges and measure every $V_i$ separately.
2. Open each contact alone and read its upper frequency $u$. Put $x=u-(V_i+V_{i+1})/2$, $y=(V_i-V_{i+1})/2$. The two-site characteristic equation gives $J_i=3(x-y^2/x)$. The receiver checks $x\ge0.25$, $|y|\le0.12$. For frequency errors at most $\epsilon$, differentiation bounds the gain error by $24\epsilon$.
3. Open **all** contacts. Estimate the 44 gains afresh from the 44 ordinary lines. Keep the lowest line out of the fit.

Here $J_i$ is the observed rate coefficient relative to a nominal $1/3$ exposure. For a ratio to the independent neutral rate $h$, divide by $3h$. All four neutral intervals contain $1/3$ with radius below $2\times10^{-31}$. No elapsed time is fitted to the charging line.

## Separating the lines

The transfer hypothesis is a stationary real path generator of the displayed form. Take $|J_i-1|\le10^{-8}$ locally in either setting and $|V_i-V_i^*|\le10^{-8}$ about the [nominal field](charged_edge.py). This coarse neighbourhood is supplied. Open and isolated gains may differ.

For each high line use its nominal frequency rounded to a millionth as receiver centre $r$. Start at the left endpoint of an isolated contact or the site with largest nominal weight in the chosen full line. Add two independent uniform waits from 0 to $W-1$, $W=2^{18}$. Turn the receiver through $r$ times their sum. Each frequency $\lambda$ acquires factor

$$
\left(W^{-1}\sum_{a=0}^{W-1}e^{-ia(\lambda-r)}\right)^2.
$$

The nominal full spacing exceeds 0.0021. The declared neighbourhood leaves every competing line over 0.002 from the centre by the row-sum perturbation bound. The isolated lower line is further away. All these differences are within $\pi$. Total competing amplitude is at most $(\pi/(0.002 W))^2$. The simulator includes every line. The parked and neutral readings need no filtering.

The deterministic delays are zero and the powers of two through $2^{100}$. Remove $r$ times this delay **after counting**. The first residual lies within one radian by the generator bounds. Integer delays alone leave aliases at whole turns per comparison. Each of 109,344 quadrature means uses $2^{22}$ independent signed trials. Simultaneous 99% Hoeffding discs have complex radius $2\sqrt{\log(2\cdot109344/0.01)/2^{22}}$. Add $10^{-10}$ numerical allowance and the competing amplitude to get $D$. With minimum observed visibility $v>2D$, subtraction of the zero-delay angle costs $\delta=2\arcsin(D/v)$. Require $3\delta<\pi$ and consistency at every doubling. Track turns with integers. The final radius is $(\delta+10^{-10})/2^{100}$.

## Why the open inverse works

Let $U$ be the nominal orthonormal eigenvectors, ordered by frequency. Form $B_{ki}=U_{ik}^2$ and $M_{ki}=(U_{ik}-U_{i+1,k})^2/6$. A plus subscript omits the lowest row. The count inference uses

$$
\widehat{\Delta J}=R(\widehat{\Delta\lambda}_+-B_+\widehat{\Delta V}),\qquad R\simeq M_+^{-1}.
$$

The [integer checks](edge_gain.py) round the nominal eigenpairs to multiples of $10^{-48}$. Component residuals of the frequency equation and squared norm errors are below $10^{-45}$. The 45 disjoint brackets exhaust the spectrum by the symmetric residual bound. Division by the separation bounds each vector error up to sign by $10^{-40}$. A rounded inverse satisfies $\|R\|_\infty<75000$ and $\|I-RM_+\|_\infty<10^{-12}$, so $\|M_+^{-1}\|_\infty<80000$.

Let $d,e$ bound the largest observed absolute shifts including uncertainty in the held and ordinary rates. For $s=\|\Delta J\|_\infty$, the generator changes by at most $a=d+2s/3$ in operator norm. In the nominal eigenbasis, eliminating the other 44 coordinates in the eigenvalue equation bounds the remainder after first order by $a^2/(0.002-2a)<501a^2$. Hence $s\le80000(e+d+501a^2)$. With $s\le10^{-8}$ and the accepted $d,e\le10^{-19}$, absorbing the quadratic contribution gives $s\le200000(e+d)$. Apply $75000(2\epsilon+501a^2)$ plus inverse and roundoff allowances, tighten $s$ with this interval and repeat once. Only then apply the lowest derivative row to the estimated shifts and add the [nominal analytic bracket](charged_edge.py) with the same remainder bound.

## Held predictions and cost

Let $q=2^{-68}$. The [tests](test_edge_gain.py) independently count negative pivots of each exact rational shifted operator at both forecast endpoints. Every interval contains just the ground frequency. All open gain radii are below $2.27\times10^{-26}$.

| Simulated setting | Predicted charging frequency in $10^{-23}$ radians per comparison |
| --- | ---: |
| Nominal | 3.926801 to 3.926896 |
| Every charged gain increased by $q$ | 11.04899 to 11.04910 |
| Only 2663–2660 decreased by $q$, only when all open | −1.887239 to −1.887144 |
| Only $V_1$ raised by $q/3$ | 50.43912 to 50.43922 |

The third change evades every isolated contact test. The fourth separates diagonal drift from gain drift. These seeded simulations draw aggregate counts for **458,621,976,576 trials**. They assume stable clocks, phase control, storage and coherence for up to $2^{100}+2(W-1)$ comparisons for the release and random waits, plus up to 94 comparisons for loading and reversal. The isolated error includes one binary64 spacing at the largest reported shift. The archived observers did not run that schedule.

If the simultaneous electric terms may also change, even exact ordinary frequencies are insufficient. For nominal lowest rate $x$, factor $G-xI=LL^T$ with a 45 by 44 lower bidiagonal $L$. Choose a bidiagonal $C$ keeping the first diagonal entry and satisfying $C^TC=L^TL+2xI$. In order, increase the squared subdiagonal by $2x$ plus the loss in that column's squared diagonal. Preserve each adjacent product by reducing the next diagonal. All square roots stay positive. Then $CC^T-xI$ preserves the 44 ordinary frequencies and replaces $x$ by $-x$. The [control](test_edge_gain.py) finds changes below $1.18\times10^{-22}$ in the electric terms and $2.36\times10^{-22}$ in gains. This is a different diagonal response. A direct [charging measurement](edge_clock.py) can discriminate it.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.edge_gain
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_edge_gain.py
~~~
