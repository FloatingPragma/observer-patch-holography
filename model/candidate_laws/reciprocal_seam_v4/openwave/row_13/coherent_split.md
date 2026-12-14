# The cheaper separation survives interference

**Leaving all eight possible starting layouts coherent still allows an upper to separate across a vacancy at a strictly lower price.** Every normalized input passing the coarse launch test has probability above 2.5 per million of this outcome after twelve free counts. At the same stop the mean price over **all** outcomes rises by more than .49 radians for every such input under the stated precision. Both comparisons use the same active generator.

[Probabilities](coherent_split.json) · [Calculation](coherent_split.py) · [Independent checks](test_coherent_split.py) · [The earlier sharp layout test](separation_work.md) · [Removing the launch selection](free_pair_gap.md)

## 2a · Leave the starting price unread

Use the [opened Level 202 path](open_tail.md) of radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated follow-ups on the same mobile pair for each of N and P. Number the twelve holders from 1557806156 through 1557806862 in the [earlier receipt](separation_work.json) from 0. Keep 1557806159 parked, the faces held, zero exterior and every electric write. Count continuing records including waits. At each D boundary only 1557804864 and 1557804352, at places 5 and 6, are in active exchange. Release at the switch from D to A and repeat A B C D three times with every appointment live. Use independent copies for incompatible comparisons.

1. Require places 0–6 to read 00CUCCC and place 11 to read C, with 0 a vacancy, C a positive and U the upper. Require the [three signs and ordered charges](mobile_nine.md#what-the-observers-can-repeat). Write U or L for the weak member in each occupied triple. Record the order. Preserve all alternatives within that answer. In particular nobody reads out the other four places or their electric links. This requires a supplied coherent analyser. A fine layout record hidden from the observers changes the experiment.
2. At count twelve require U at 0 and vacancy at 1, and require the three signs and same order again. On the D contact accept two equal nonpositive labels or the two positives of a single sign pair. Require the squared electric readings summed over the eleven links to be below the indicated input floor. Count all other outcomes as misses. The receipt uses 1,4,5 for C,U,L.

At entry no contiguous singlet cut passes. Both ends of the occupied sequence are positive and the first even sign excludes a determinant division. At the exit the upper across the gap is a singlet and the remaining eight form a singlet. The companion stays outside the nine. These are shared readings of occupied ranks. They need no identity assigned to an individual upper between the stops.

On the input and every accepted output the D exchange sign is even. The [active price](../../SPEC.md#switching-contacts) reduces to the sum of squared electric readings in thirds divided by 108, on subtracting the common parked term. Thus the successful output price is below **every** compatible input price by at least 1/108. No subtraction of an assumed mean input price is needed. The claim is about separated spectral ranges. An actual first price reading can disturb the superposition. Even then, an ideal projection within the allowed space leaves the lower probability bound intact.

| Guide and order | Input square floor | Reachable accepted layouts | Probability floor per million selected launches |
|---|---:|---:|---:|
| N ULL | 38 | 11 | 3.5 |
| P ULU | 35 | 18 | 11 |
| P UUL | 35 | 16 | 2.5 |

The initial admission probabilities sum over the same disjoint alternatives as the [sharp test](separation_work.md#1--rates-controls-and-precision), exceeding .00009 N and .0066 P across the respective two-line preparations under its calibration. Multiplying by the conditional floors gives over 3.15 × 10⁻¹⁰ N and 1.65 × 10⁻⁸ P per original attempt. This result requires the specified coarse preparation. It leaves the unfiltered low lines untested.

## 1 · Why no destructive interference can remove every hit

Each order permits eight layouts and the unique three-even colour ray. Form the matrix M from those eight amplitudes to all accepted terminal layouts with the same ray. The hit probability is the squared output norm. The calculation keeps the full five colour directions in flight and sums amplitudes before testing. It uses the [integer propagation bounds](separation_work.md#1--rates-controls-and-precision) with the expanded set of target layouts. Each active layer closes under swaps on at most 1,620 layouts after intersecting forward and backward reach. The 45 factors give amplitude error below .000006 per column, hence operator error below .000017 by the Frobenius bound.

For each rounded matrix test M†M minus b²I by exact integer elimination on its real representation. The leading minors are positive for b equal to .001910, .003420 and .001620 respectively. Subtract .000017 and square to obtain the table. This includes mixtures by linearity. The thresholds were selected after the calculation. Holding just 0–1 at count nine removes all upper arrivals at twelve. The two earlier D stops at four and eight cannot yet give any arrival.

**Interference control.** Prepare equal sums and differences of starting layouts 2 and 3 in the N receipt, indexed from zero. Both have 38 squared units. The two hit rates are about 390 and 71 per million. A layout mark before release gives about 231 for either sign. On each guide the receipt lists one such pair chosen for a large contrast. The numerical error in these control probabilities from the integer amplitude bound is below .7 per million. Absolute error below 10 per million on each of the three rates still distinguishes them.

## 2a · Does the guide lose work on average?

On fresh copies read the electric sum divided by 432 as an acceptance probability and the D odd sign as a second frequency. All layouts have squared sum below 432. Read just before the last D visit at count eleven. Four times the first probability plus π/2 times the second gives the D mean, conserved through the last visit. Its change since the release boundary equals the cumulative mean switching work in phase units. The independent whole-guide calculation uses all 55,440 layouts. It also checks the hit probabilities before D since the accepted projectors commute with that visit.

Use the eight sharp input layouts, then each pair i < j in lexicographic order with relative phases 1 and i at equal weight. The 64 readings per setting are in trillionths. For two diagonal means a,b the pair means give the real part of the off-diagonal entry plus (a+b)/2 and minus its imaginary part plus (a+b)/2 respectively. Subtract the known input diagonal. Exact integer elimination gives a lower bound .495 for the resulting mean change matrix using 1.570796327 for π/2. With absolute error 10⁻⁵ per frequency including rounding and calibration, each inferred mean costs at most e = (4 + π/2)10⁻⁵ + 10⁻⁹ in error. Each matrix entry costs at most 2√2 e and the norm at most eight times this. The lower bound stays above .49.

This excludes extracting mean D work with this cycle on the selected inputs. General passivity would require controlling every allowed cycle. The cheaper terminal event excludes a strictly positive endpoint increment necessary for every split here. Other members can rearrange, and the initial projection, opening, transient work and receiver have no mechanical calibration. The [closed four-visit threshold](finite_threshold.md) concerns a different release. Neither a free escape energy nor a rest mass follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.coherent_split"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_coherent_split"
~~~
