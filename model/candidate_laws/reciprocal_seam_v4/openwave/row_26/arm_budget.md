# How many preparations does a bounded screen reading need?

**A bounded area score that reads just one side cannot balance arbitrary pulse widths at a fixed cost.** On the E side an explicit construction achieves the necessary linear order in the number N of sweeps per label unit. On the D side even that cost fails if the equality must hold for every real finite train of taps. Both teams can still estimate the source using repeated sign averages.

[Measured inputs and control bounds](arm_budget.json) · [Calculation](arm_budget.py) · [Independent pair checks](test_arm_budget.py) · [Joint detector with both paths](area_order.md)

## 2a · The admissible measurements

Keep the [signed release](mark_limit.md), blank and centre at \(1/2\), with the same real primitive on the pairs of directions. The angular weights sum to one. An instrument may use one side of **every pair** and L independent repetitions. The preparation is the only dependence on the drive. Include all trials. For each radius r require an answer in [0,1], ordered in r on each attempt, with blank mean \(p=r^2\). The proposed physical meaning is proper area at matched volume, divided by blank horizon area. This is a test of that meaning if it is established separately.

For \(q=\sqrt{1-r^2}\), the [enclosing comparison](shell_readout.md) predicts a loss of mean answer per unit drive
\[
 W(r)/\eta,\qquad W(r)=[E-q(P+M/4)]/(2r).
\]
Here η is the boundary entropy per area in the stipulated units. M, E and P come from the [E-side counts and signs](single_stop.md). The effective field interpretation requires the specified limit. At finite N the exact target here is the sign quadrature.

**Lower bound.** Let b be the occupied norm, measured as \(1/c-1\) at unit strength with empty probability c. Either team alone sees no coherence between blank and occupied. To first order all records are blank with probability \(1-Lbt+O(t^2)\) at drive t, and the other contribution to the mean is nonnegative. Therefore
\[
 L\eta\ge W(r)/(p b)=W(r)/(r^2 b).
\]
This uses no independence between answers at different radii and holds even for joint instruments on the selected copies. A conditional answer after discarding misses, a statistic computed nonlinearly from estimated probabilities or a detector of both sides is outside this restriction.

| Sweeps per unit | One centred tap | Three taps | Width 1/80 | Width 1/160 | Width 1/320 |
|---:|---:|---:|---:|---:|---:|
| 960 | 243.86 | 325.13 | 96.64 | 182.03 | 292.79 |
| 1920 | 487.74 | 650.31 | 98.26 | 193.64 | 364.24 |
| 3840 | 975.48 | 1300.64 | 98.68 | 196.89 | 387.45 |
| 7680 | 1950.97 | 2601.30 | 98.79 | 197.73 | 393.96 |

The table gives lower limits on \(L\eta\) at \(u=1/4\). Centre the taps at \(3N/8\), with weights \(1/\sqrt\pi\) or \(2(1,2,1)/\sqrt{15\pi}\) on three consecutive ticks. Both have \(b=1\). For the latter, centred differences put weights proportional to \(1,4,0,4,1\) at the five stops. Thus \(M=2N/3,\ E=N/3,\ P=N/6+16/(15N)\), giving \(N(1-q)/(6u^3)-8q/(15u^3N)\). The simulated calibration uses two continuing records per sweep, prepared paths long enough for the whole support, and the same [measured lag coefficients](../row_28/guide_current.md). All relative lags fit the 770-sweep record.

**Keep the two limits separate.** Fixed smooth widths in the last three columns have finite limits. Narrowing a smooth compact primitive \(g((s-1/2)/d)\) after taking the [current limit](mark_limit.md) leaves the double integral of squared differences divided by squared separation invariant. Thus b stays fixed, while \(M=\pi\int h^2\) grows as \(1/d\), \(E=M/2\) for centred even profiles and \(P=M/4+O(d)\). A physical cutoff on d would matter. The first two columns test the finite rule down to individual taps.

## A positive control with the right order of cost

This construction deliberately implements the target. It shows why matching the target by design cannot identify a physical surface.

On the occupied E sector take the matrices A and B giving \(E\) and \(P+M/4\) from the [three moments](single_stop.md), before blank division. With a blank collar, entries at separations one and three are real, at four purely imaginary, and at two may have both parts. This follows by multiplying the bulk matching matrices. Keep the cone inside the observed window. Use eleven equiprobable settings per copy.

* Count the sites for the diagonal.
* At each separation j from one through four use two disjoint pairings, splitting the left indices i by the parity of \(\lfloor i/j\rfloor\). Read in the basis \((|i\rangle\pm\bar z|i+j\rangle)/\sqrt2\) with \(z=1\) at one and three, \(z=i_{\rm imag}\) at four, and each of these as separate settings at two.

Use the two numbers a,b equal to eleven times the diagonal at the hit or eleven times the signed real part of the respective matrix entry times \(\bar z\). An unpaired occupied site contributes two zeros. These coherent pair projections require additional apparatus. The [checks](test_arm_budget.py) reconstruct the answers from individual plus and minus probabilities. Randomization gives the matrix expectations without the launch label.

If all copies are blank return \(r^2\). Otherwise use the first occupied pair in fixed order. Return
\[
 r^2 - \frac{w(r)}{L\eta},\qquad w(r)=\frac{a-qb}{2r}.
\]
At zero drive the weights of these branches differentiate to the angular shares times the occupied norm for each repetition. The conditional normalization cancels it, yielding the required loss. Keep the rule fixed across drive. For every possible pair outcome it suffices that \(L\eta\) dominate \(|w(u)|/u^2,\ |w(v)|/(1-v^2)\) and the absolute derivative \(|b/q-a|/(4r^3)\) on the band. The [finite bound](arm_budget.py) uses \(v=1/2\), both endpoint values of \(1/q\) and the smallest denominator. Rounded upward, 13,854 suffices at stop 360 and 17,820 at stop 408. These conservative upper bounds concern the 404-site window. They make no claim of optimal coefficients.

In a window with \(O(N)\) cells the bounded turns give \(K=O(1),\ T=O(N),\ V=O(N^2)\) in operator norm. Hence every coefficient of A and B is \(O(N)\) at fixed clock labels. Eleven settings suffice at every size. Together with the tap lower bound this proves the linear order of the necessary budget for E in this class.

## 2b · Why the other team's cost differs

Suppose the D team achieved exact equality with \(L\eta/N\) bounded on an unbounded sequence, for every compact real train about \(3N/8\). Compress its [0,1] instrument to exactly one occupied path at a time with every other path blank. The blank minus each compressed effect has norm at most one. Average over repetitions and angular weights. The result is one bounded D score whose expectation on the unnormalized packet is \(W(r)/(L\eta)\). Multiplication by \(L\eta/N\) would give uniformly bounded scores for \(W(r)/N\).

For any fixed finite train of integer offsets, \(E/N-M/(2N)\) and \(P/N-M/(4N)\) vanish in the limit. Thus the same scores, rescaled by \(4r/(1-q)\), would converge on all these tests to the D-side price \(M/N\). The [spectral obstruction](../action_probe/difference.md) excludes this. It follows that \(L\eta/N\) must diverge under that exact requirement. No such conclusion follows for a small fixed menu of smooth sources.

**Connection to gravity.** The [OPH finite implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) uses a physical fixed-volume entropy comparison. [Jacobson's equilibrium argument](https://arxiv.org/abs/1505.04753) identifies why that comparison matters for small balls. [The AdS argument](https://arxiv.org/abs/1308.3716) also needs its own identification of boundary entropy with geometric area and of stress with the asymptotic metric. Neither supplies an OPH area instrument. Likewise [causal set reconstruction](https://arxiv.org/abs/1903.11544) motivates checking how event counts correspond to physical volume. Repeated preparations and extra angular settings in this budget count measurement resources. They have no demonstrated calibration to a horizon area, elapsed cosmic time, Λ or G.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.arm_budget` from the repository root.
