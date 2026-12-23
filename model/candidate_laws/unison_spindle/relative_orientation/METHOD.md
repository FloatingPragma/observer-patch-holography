# Can a clock comparison ignore every central rotation?

A change in either real trace can be entirely electrical. A phase common to a block changes that reading while preserving its complex magnitude. Here are two tests with distinct protections against this effect. They use the actual opening contrasts and the specified detector law. No elapsed time in seconds enters. The final law remains open.

[Orientation plan](PLAN.md) · [New panel](FRESH.md) · [Step plan](STEP_PLAN.md) · [Readings](README.md)

## 1 · What is independent of the electric phase?

In the [native action](../../unison_loom/ACTION.md), a central turn by $\theta$ multiplies the complex loop traces $a,b$ by $e^{i\theta/3},e^{-i\theta/2}$ respectively. The turn can vary on every ring at every report. The phase of $a^3 b^2$ is unchanged. Reversing the traversal conjugates the product.

There is a simple sense in which this comparison is forced. On nonzero traces fix the two magnitudes. For any phase combination with integer coefficients $j,k$, invariance requires $2j=3k$. The primitive solution is $(3,2)$. Conversely, if the two phases change by $u,v$ with $3u+2v=2\pi n$, choose integers $i,j$ with $3i+2j=n$. Then $\theta=3(u-2\pi i)=-2(v-2\pi j)$ realizes the change. Thus the two magnitudes and this phase separate the central orbits of the trace pair. This statement concerns the measured traces. More than one link history can give the same traces.

In particular $\Im(a^3 b^2)=0$ holds exactly when a common central turn can make both traces real. The same calculation with multiples of $\pi$ gives the turn. If either trace vanishes, rotate the other alone. Arbitrary signed real heights with any central phase therefore give a falsifiable alternative. Arbitrary **independent** phases of the blocks need the second test below.

## 2a · Predict the direction

The [reader](orientation.py) uses the [field replay](../../unison_loom/READER.md). Predict the two complex means $A,B$ from the opening contrasts and transaction words through the previous report, including the first contrast that prepares the links. The sign mask verifies the appointments. It gives no hand outcomes. Withhold all loop quadratures. Only after producing the forecast disclose the two measured radii $r=|a|,t=|b|$. Keep the measured angles hidden.

The unpulsed repair uses the opening differences to decide allocations. The trace errors enter neither subsequent transfers nor stopping. Under independent Gaussian errors of variance three per real component, conditional on the inputs the detector angles given the radii are independent. For instance the angular density for $a$ is proportional to
$$
 \exp\{r |A| \cos(\alpha-\arg A)/3\}.
$$
Integrating against $e^{3i\alpha}$ gives a factor $I_3(r|A|/3)/I_0(r|A|/3)$ times $e^{3i\arg A}$, using the Fourier coefficients of the exponential. The second angle contributes order two. Their product gives the [planned expectation](PLAN.md) $m$ of $s=\sin(3\arg a+2\arg b)$. This calculation concerns the ideal instrument distribution. The pseudorandom numbers are treated as draws from that model.

### Finite checks

Under the real-height alternative for the means, choose the turn making both means real. Conditional on the radii, conjugation preserves the observation law and reverses $s$. Thus the signs of the nonzero $s$ are independent fair signs conditional also on all their absolute values. For any fixed forecast $m$ made without the signs under test,
$$
 \mathbb{E}\left[\frac{\exp(2ms)}{\cosh(2ms)}\right]=1.
$$
The product has mean one, so a log score of at least $\log(1000)$ has probability at most 0.001 by Markov's inequality. The forecast need not be correct for this bound. A shifted or reversed forecast reaching the same threshold vetoes attribution.

If the calibration and field prediction hold, the variables $m(s-m)$ are conditionally centred with ranges of length $2|m|$. Hoeffding's inequality gives the two-sided limit $\sqrt{2\log(2000)\sum m^2}$ at risk 0.001. This is a separate check of a weighted mean. Passing it alone cannot establish the model. The same conditional arguments allow the two observers to share every packet. Count one field per matched pair. The [second calculation](independent.py) reconstructs the native force and link drift directly from the received comparisons with a different matrix product order and exponential routine. It adds angles instead of multiplying the traces. [Quadrature tests](test_orientation.py) also integrate the angular law directly.

## 2a · Predict a step from the magnitudes

Use only the first two reports. At contact $e$ the first comparison sets a link $U_e$ and the electric variable starts at zero by preparation. Compute the first right gradient $G_e$ from the opening contrast. With kick coefficient $g$, drift coefficient $d$, transfer $f_e$ and central generator $Y$, the next link is
$$
 U'_e = U_e \exp\{d(f_e Y-g G_e)\}
      = U_e\exp(-gd G_e)\exp(df_eY).
$$
The central factor commutes through every block and changes only the phase of a loop trace. Thus a prediction of each block's **squared magnitude** at the next report needs no transfer and only the product $p=gd$. Let $M_j(p)$ be the resulting trace prediction for ring $j$ with central factor omitted. Split the rings by the sign of the derivative of $|M_j(p)|^2$ at zero, using the product rule and $-U_e G_e$ on each forward link. Reverse steps take the adjoint derivative. Neither report's measured trace enters this split.

For a group of $n$ such readings let $\mu(p)=\sum_j|M_j(p)|^2/n$. Conditional on the opening settings and continuing to the second report, the sum of the $n$ observed squared magnitudes divided by three has noncentral chi-square distribution with $2n$ degrees of freedom and noncentrality $n\mu(p)/3$. This follows by whitening the $2n$ independent real errors. The transfer and any extra block phase may vary arbitrarily provided they do not depend on these errors. The distribution depends on the means through their total squared norm alone. [Invert](step.py) the two tails at 0.0005 each, retaining separate comparisons on each block and sign group. The four allowances sum to 0.004. This covers the common product for the stated two-report model conditional on the numerical envelopes.

### Covering the product range

Each of the two incident rings contributes a unitary with a possible sign and weight at most $6/5$ to the gradient before skew projection. The skew part has norm at most $12/5$. Subtracting a scalar trace affects only the phase. Removing the middle of the spectral range of each skew block leaves generator norm at most $12/5$. This holds before any measurement of the product.

There are at most six factors in a loop and another six in its conjugate. A derivative on one exponential costs at most $12/5$ in operator norm. A trace of a block of size $b$ costs at most $b$ times that norm. The multinomial rule gives
$$
 |\mu^{(k)}|\le b^2(144/5)^k .
$$
For $N=48$ Chebyshev roots scaled to $[-1/2,1/2]$ the monic node polynomial has supremum $2/4^N$. Hence the interpolation error is at most $2b^2(7.2)^N/N!$, below $2.1\times10^{-19}$. Use 100,000 equal cells. Pad each interpolated midpoint by that error and $28.8 b^2$ times the cell half-width. Add $10^{-7}$ in squared magnitude for numerical error. This last allowance is a numerical assumption. A direct recalculation using the other force and exponential at five specified products checks its scale. The tests also check the slope split by finite differences. Retain the full cell whenever its padded range meets the confidence interval. Products outside the chosen branch are untested.

## 2b · What could be shared?

The two reports allow a common dimensionless step $\sqrt{gd}$ when the inferred product is positive and the specified action fixes the interpretation. The transformation $(g,d)\mapsto(cg,d/c)$ for $c>0$ preserves every magnitude forecast here. This experiment alone cannot time one operation independently of the interaction strength. It compares field responses on the same origin reports and does not synchronize clocks. The odd orientation signal is available in the surface rule. Establishing a third spatial direction would still need an independent comparison that distinguishes a normal displacement from surface transport.

## A bound even if there is no common rate

The same four confidence intervals also constrain an alternative with no common product at all. Retain the opening preparation, block sizes, detector distribution and second-report split. Allow any unitary update in each block. Let $[L,H]$ be the confidence interval for the mean squared signal in one group, $\mu_0$ the prediction with every magnitude unchanged from the prepared opening and $b$ the block size. If a fraction $r$ of the group changes in magnitude, the group mean moves at most $b^2r$ since each squared trace lies in $[0,b^2]$. Thus
$$
 r \ge \frac{\max(0,L-\mu_0,\mu_0-H)}{b^2}.
$$
Allow the stated numerical margin on both endpoints. These are simultaneous lower bounds on the **fraction of ring readings** whose signal magnitude must change. The two blocks can refer to the same ring. The bound requires no equality of clock rates, no choice of branch and no calibration of the electric phase. It relies on the prepared first links and the specified instrument. It counts neither moving particles nor independent observers.

### Why keep the branch restriction?

There is a finite list of eigenvalues for the first gradients on any fixed finite panel. The tuple of their phases at integer products lives in a compact torus. Two arbitrarily far separated integers give arbitrarily close tuples, by taking a convergent subsequence. Subtracting these integers gives arbitrarily large common returns as close to the identity as desired. Adding such a return to a candidate product makes all the continuous trace forecasts arbitrarily close to their original values. Consequently, these conditional magnitude observations alone cannot exclude every distant alias of an interior fit without a further restriction on the response. The compact branch and the fixed action are real assumptions.
