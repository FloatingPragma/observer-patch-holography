# Release both mobile lines without an initial tag measurement

**After twelve counts, a neutral upper can be found across a vacancy while all three rank signs pass and the active price is below every launch mean.** This occurs more than 7.9 times per million N launches and 247 per million P launches for every mixture or superposition on the respective pair. The incoming price already has weight at the least possible price of the separated reports. Thus an individual low endpoint need not have lost price during the flight.

[Probabilities](free_pair_gap.json) · [Fast replay](free_pair_gap.py) · [Bounds and controls](test_free_pair_gap.py) · [Earlier launch with a tag requirement](coherent_split.md)

## 2a · Count every launch

Take the two [mobile lines](../row_14/mobile_charge.md) of each inventory before A. As in the [opened path](open_tail.md), add vacancies at observers 1557806156 and 1557806145 as places 0 and 1 before the original ten holders from 1557806147 through 1557806862. The parked companion at 1557806159 is an upper on N and a lower on P. Keep zero exterior and parked faces. These are prepared follow-ups on Level 202 radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Each initial line is stationary under the earlier **closed** sweep. Coherent combinations stay in their span. Opening the guide changes the sweep.

From the D to A switch, count continuing records including waits. Leave all eleven appointments and electric writes live. At a chosen stop after D ask the following questions, scoring zero for every miss. No initial tag, position or price measurement selects these attempts.

* Do the first two holders record upper and vacancy, respectively? This isolates one colourless upper from the other eight members along the enrolled path. The companion stays outside the nine.
* Also require [three consecutive occupied triples](mobile_nine.md#what-the-observers-can-repeat) each containing two positives with even sign. Keep any charge order. On the D contact between 1557804864 and 1557804352 at places 5 and 6 require either identical nonpositive labels or both positives of a single sign pair. These give a definite even D sign.
* Also require the sum of the eleven squared electric readings in thirds to be at most 36. Since the D exchange term vanishes on this output, its full active price is at most 1/3 in phase units. Subtract the common parked term throughout.

| Joint probability floor per million attempts | N | P |
|---|---:|---:|
| All three requirements at eight | .33 | 369 |
| Upper and vacancy at twelve | 5,900 | 12,300 |
| Also three tags and even D as specified at twelve | 70 | 606 |
| Also price at most 1/3 at twelve | 7.9 | 247 |

No upper reaches 0 by count four. Withhold only 0–1 at five and nine, keeping its electric wait. No upper can reach 0 by twelve. The contacts at five and nine are its only opportunities after count one when both places are empty. The tags here are **terminal**. This measurement cannot claim their persistence or the creation of a new split from an initially intact body.

## 1 · A sharp obstruction at the bottom of the price range

At release and on the upper-vacancy output the possible squared sums have identical minima, **12 on N and 29 on P**. Interchanging the upper at 0 with a vacancy farther along the open path restores two initial vacancies while leaving every cut unchanged. Conversely exchange the initial vacancy at 0 with any upper. The independent test enumerates both sets. The exchange term is positive semidefinite. It commutes with the upper-vacancy question on sites 0 and 1 at D. Thus no output with this gap can have D price below the stated floor divided by 108.

On separate copies at release ask for the minimum squared sum, the three even signs on the six positives in rank order, and the specified D pair condition. Here there is no triple occupancy requirement. The joint answer has probability above 86 per million N and 1,173 per million P on every input, placing the floor in the incoming spectrum actually sampled. This precludes the stronger [disjoint price ranges](coherent_split.md) obtained after restricting the launch.

At twelve, replacing the cutoff 36 by the respective minimum in the full terminal test gives over .9 per million P and exactly zero N. At eight both are zero. Both initial vacancies at 0 and 1 must remain within the forward reach from 1, at most place 4 by eight and 6 by twelve. The second vacancy in any qualifying minimum layout is beyond place 4 on P and beyond 6 on N. This support argument permits interference. It assigns no observed paths to the vacancies.

## 2a · Work over all outcomes can reverse sign

On fresh copies read the squared sum divided by 432 as an acceptance probability E. Independently read the odd sign probability B on D including the electric write. The [full active price](../../SPEC.md#switching-contacts) has mean 4E + (π/2)B. Its initial value exceeds .461 N and .528 P. The change from release to twelve includes **all** switches from D back to D. Each visit preserves its own generator mean.

| Change at twelve, illustrative means | Line 1 | Line 2 | Equal sum | Equal sum with relative i |
|---|---:|---:|---:|---:|
| N | +.08412 | +.09796 | +.08443 | +.10202 |
| P | −.00108 | −.02196 | +.05033 | −.06884 |

Every N input gains over .076. The two P lines each lose over .0008 while changing just the relative phase of a superposition reverses the mean change. The [coarsely selected P inputs](coherent_split.md) all gained price. Selection matters. These numbers cover the indicated switching protocol, excluding preparation, opening and readout costs. They establish neither a mechanical dissociation energy nor an ordering of rest masses.

## Numerical scope

For each reading the receipt lists trillionths on the four inputs in table order. If these means are a,b,x,y, put m=(a+b)/2. The minimum over the pair is m−√[((a−b)/2)²+(x−m)²+(y−m)²]. Allow absolute error 10⁻⁸ per probe probability including gate propagation and rounding. This costs at most 4×10⁻⁸ on a probability minimum. With an additional launch map error δ=10⁻⁵ in norm, subtract δ from the square root of that lower bound before squaring when positive. For each active mean allow (4+π/2)(4×10⁻⁸+2δ+δ²). These are simulated sensitivity requirements.

Shifted inverse iteration at the registered phases recovers just two columns from each closed guide. The original closed sweep checks their residual below 2×10⁻¹¹ and the phase match within 10⁻⁹. Use the [N](steady_floor.md#counting-the-lines-and-numerical-scope) and [P](../row_14/mobile_charge.md) spectral isolation and 1.1×10⁻¹⁰ assembly allowance in the symmetric neutral sector. All other eigenvalues lie farther than .000029 from the selected phase. Thus the two-column error up to phase is at most 2(2×10⁻¹¹+1.1×10⁻¹⁰)/.000029 < δ. The `selected` entries cross-check the previous launch test on copies, with no selection during the open propagation.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.free_pair_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_free_pair_gap"
~~~
