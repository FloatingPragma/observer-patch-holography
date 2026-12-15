# Two counters measured on the same release

**Both triples together identify all 41 stationary directions at the sixth mark.** They need their initial counts and their final counts. The four [cosine drives](singlet_modes.md) need only the initial joint histogram. These comparisons use matched copies of a preparation. One history does not identify its own distribution.

[Exact results](joint_counters.json) · [Program](joint_counters.py) · [Independent replay](test_joint_counters.py)

## 2a · Read the two ends together

Use the [nine named holders](nested_screen.md), Level 202 radius 3000, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. These are simulated follow-ups on the three equal-charge colours with fixed exterior. Start just before DG. Count continuing writes, including waits. The repeating visits are DG, GH, GI with BC, CD with BF, DE with AB.

On each designated visit record the number \(N_G,N_B\) of singleton-class names (colour 2) in GHI and BFA. Use one aligned axis. These records are linked by trial identifier and contacts, without a common proper clock. At all nonterminal marks supply projective counters that preserve coherence within **each total**. Resolving individual names and then forgetting their locations is a different intervention. Terminal counts can use ordinary names. Retain every trial.

Use the full-rank reference and the [41 centred sine and cosine coordinates](joined_probes.md#the-21-stops) of the *original* stationary singlet preparation. There is no charged handoff here. Use the same absolute dial sum bound 1/16. The preparation repeats before measurement. It need not repeat after the first count.

## The shortest comparisons

On just the four cosine drives of orders 1 through 4, measure the four initial probabilities
\[
 \Pr(N_G=0,\ N_B=j),\qquad j=0,1,2,3 .
\]
These are joint frequencies per attempted release. Subtract the four blank values and multiply by the [recorded inverse](joint_counters.json). Absolute error \(\epsilon\) per difference costs less than \(4000\epsilon\) per recovered dial. This one terminal survey can distinguish the two changes invisible to both separate triples. It uses no motion.

On the full family the ranks for **raw count histories** are

| Marks | Nonempty words | Four cosines | All 41 |
|---|---:|---:|---:|
| 0 | 10 | 4 | 7 |
| 0,1 | 22 | 4 | 16 |
| 0,5 | 46 | 4 | 34 |
| 0,6 | 61 | 4 | 41 |
| 0,10 | 82 | 4 | 41 |

Only DG changes the GHI count. Only BC changes the BFA count. With both counts taken at 0, any further questions about those totals up to mark five can see at most one update per end. Repeating a count before its next boundary encounter leaves the same projected branch. Recording one update while omitting the other gives a marginal of the two-update table, since the first two boundary contacts have disjoint supports and the intervening GH is internal. Thus six is sharp in this fixed-start count protocol. At six the second DG has acted. The reading at 0,6 requires no intervention between.

## Keep just signed changes

Subtract each recorded count from the next. A single sweep has just one crossing opportunity per end. A change over two sweeps gives a **net** count and can hide reversals.

| Marks | Rank using separate trials, four / all | Joint words | Joint rank, four / all |
|---|---:|---:|---:|
| 0,5 | 0 / 2 | 9 | 3 / 6 |
| 0,10 | 4 / 8 | 23 | 4 / 22 |
| 0,5,10 | 4 / 14 | 75 | 4 / 41 |

The last table is identical at 0,3,8 because no boundary is active between 3 and 5 or between 8 and 10. The first changes alone have identical marginals whether or not the other end is measured. This fails at the next encounter. In the steady mixture uniform over all 42 singlets, compare the mean positive loss \(\max(N(0)-N(10),0)\) with **both** counters against **only the selected end**, with no intermediate mark. The exact changes are \(-1/40320\) at G and \(-19/13440\) at B. Forgetting the other reading is not equivalent to omitting that measurement.

## Verification and limits

For each initial count bin mask the columns of the integer determinant basis. Each turn replaces the two real and imaginary row arrays a,b by \(a-Sb,b+Sa\), with S the row exchange. Mask again at each intermediate question. The final Gram matrix in each bin is divided by \(2^n\) for n individual contacts, since the removed phase is common. Contract with the prepared coefficients including the inverse basis Gram matrix. Signed words pool **probabilities**, after recording initial counts. The program checks normalization, computes rational ranks and verifies exact left inverses. The 41 directions exhaust the stationary trace-zero inputs by the [simple sweep spectrum](singlet_modes.md) and the certified rank itself.

For the full family subtract reference frequencies and apply \((M^T M)^{-1}M^T\) where M contains the 41 exact response columns. Maximum row absolute sums are below 11,476,316 on the raw 0,6 survey and 9,430,238 on the signed 0,5,10 survey. These amplify per-bin errors. Exact identifiability offers no assurance of practical precision.

**2b · Scope.** An initial joint reading can predict a later response through calibration of the preparation. This does not establish an inward flux of physical probes, a proper area or volume, or time elapsed between the two groups. Such a survey still needs the [independent boundary test](physical_balance.md).

Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.joint_counters"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_joint_counters"
~~~
