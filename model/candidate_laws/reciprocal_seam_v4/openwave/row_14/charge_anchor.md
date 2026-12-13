# Can a blind receiver tell which charge was recorded before filtering?

**Yes, weakly, and the preferred answer reverses.** Require the minority weak member in the first of three tagged triples. At release the first charge answer predicts the more frequent terminal answer. At counts 52, 56, 60, 64 and 68 the opposite answer is more frequent for **both** early charges. Replacing the guide by a fresh unbiased preparation erases that distinction. The same low mean costs and conserved return bounds hold for both released ensembles. They allow this reversal.

[Joint probabilities](charge_anchor.json) · [Calculation](charge_anchor.py) · [Checks](test_charge_anchor.py) · [Six terminal patterns](low_profile.md)

## Record the charge first

Use the [same signed ten](../row_13/escape.md#one-launch-and-one-release) on the twelve holders from 1557806156 to 1557806862. The Level 202 path comes from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated follow-up with fixed zero exterior, full electric writes and parked faces.

Start each attempt with a uniform mixture of the six columns of the [low preparation A](../row_13/protected_split.md#how-the-input-is-made). On this guide use the [charge and even-sign comparison](low_profile.md#one-charge-comparison). Require one companion on the last two holders and nine occupied reports among the first ten. Each consecutive triple of those nine has two colours and a weak member. All three positive-rank pairs must be even.

* N₁ has an upper companion, a neutral nine and charges (+2, −1, −1) on the triples in thirds of e.
* P₁ has a lower companion, a positive nine and charges (−1, +2, +2).

Keep just the N₁, P₁ or miss record. Preserve coherence within each outcome, including between the two companion addresses. Retain each charge answer at the source and keep it hidden from the receiver. On success ask the **single** question AA† on the whole guide. This supplied comparison projects back into the low space. It can change the charge. A sharp record of the interior layouts, end address or separate mode would change this instrument. No electric record is dropped from the coherent dynamics. The two charges of the nine have different compensating companions and the same total charge on the guide.

On return take four [one-sweep yes filters](../row_13/filtered_split.md) with Z = (I + exp(1.82 i) U)/2. Use every pass without any input correction or phase-dependent reweighting. Release only after the fourth yes. The holders count continuing local records starting at this release, waits included. On fresh trials make one terminal measurement with the same N₁ and P₁ tests. There are no interventions in free flight.

| Early label | Recorded | Also back in A | Released after four passes |
|---|---:|---:|---:|
| N₁ | 5,530.39 | 105.34 | 101.00 |
| P₁ | 3,390.05 | 30.80 | 29.21 |

These are rates per million A attempts. The cost of preparing A is separate. Most attempts with a recorded early answer never reach release.

## Predictions with the early record hidden

For each early label divide the joint frequencies by its release frequency. Each pair below gives N₁ then P₁ per million **released** trials. The unlisted majority are misses. The restart control replaces the returned guide by a fresh uniform A, independent of the early label, before the same four filters. Its column applies to either early label.

| Count | Early N₁ | Early P₁ | Restart |
|---:|---:|---:|---:|
| 0 | 19,243 / 2,020 | 2,338 / 10,882 | 5,553 / 3,460 |
| 52 | 2,013 / 2,718 | 4,961 / 1,123 | 5,146 / 3,129 |
| 56 | 1,869 / 2,308 | 4,522 / 935 | 5,364 / 3,136 |
| 60 | 1,894 / 2,154 | 4,162 / 820 | 5,543 / 3,059 |
| 64 | 1,892 / 2,111 | 3,849 / 822 | 5,573 / 2,824 |
| 68 | 1,816 / 1,985 | 3,542 / 994 | 5,497 / 2,546 |
| 72 | 1,749 / 1,686 | 3,178 / 1,379 | 5,439 / 2,378 |
| 76 | 1,850 / 1,371 | 2,728 / 1,979 | 5,469 / 2,382 |
| 80 | 2,221 / 1,245 | 2,207 / 2,808 | 5,533 / 2,527 |

Balance the two labels equally among releases. Conceal the number of failed source attempts and any label-dependent timing. On a terminal N₁ answer guess early P₁ and conversely. Guess by a fair coin on a miss. If d is the frequency of terminal P₁ minus N₁ on each label, accuracy is 1/2 + (d_N − d_P)/4. It exceeds .50067 at all five listed stops 52 through 68. The reversal was found by exploring 52 and 64. At 72 one sign fails, at 76 the rule still beats chance slightly and at 80 it falls below .49962. Restart gives exactly half. These are predicted probabilities. The advantage would require many independent attempts to resolve.

**Change the comparison.** In the pooled control ask only N or P, keeping minority position coherent on the early pass. This also changes the preparation. At every tested count both sources favour N by more than .009. At 52 early P gives .022711 for N and .002117 for P. A changing preference for the first position does not identify the total charge of a persistent body.

## Why the low bounds transfer

For either early projector Q let G = A†QA, Y = Z⁴A and Vₜ the free motion after release. Projection back into A leaves AG. Thus the release rate is tr(G Y†Y G)/6. For terminal projector T the joint rate is

    tr(G Y† Vₜ† T Vₜ Y G) / 6.

The calculation uses coherence through all these operations. In the restart bank the receipt starts from the fresh A trial, equivalent to G = I for this formula. For joint probabilities per original attempt multiply the restart bank by the earlier return rate. The two comparisons in the [receipt](charge_anchor.json) restore the six orders of the four neutral ranks for each projection. The replay also builds the occupied triples directly and expands four passes by binomial coefficients for an independent count-60 calculation.

Both outputs lie in the [four-pass space C](../row_13/filtered_split.md#why-add-one-more-pass). Polar normalization is invertible on the six coefficients, so it does not change this space. The all-input bounds on free releases therefore apply before the terminal question. They do not apply to the post-measurement charge branches. At absolute error 10⁻¹⁰ per original-attempt joint or release frequency the least release rate exceeds .000029. Each normalized rate changes by less than 7 × 10⁻⁶, even allowing error in its denominator. The checks include this allowance. This is a required precision including modelling, calibration and rounding.

The preparation filters can move or replace the constituent assignments. This experiment establishes statistical memory of an earlier charge record with an explicit failure of the same-answer rule. It provides no identification of a permanently neutral or positive nine.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.charge_anchor"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charge_anchor"
~~~
