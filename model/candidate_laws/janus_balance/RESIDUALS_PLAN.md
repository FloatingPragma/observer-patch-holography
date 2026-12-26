# Verification plan for the weighted erasure residuals

## Record and scope

This plan freezes a retrospective reproduction. Dot and Arithmon explored the
weighted residuals with both campaigns open. The exploratory windows include
both group sizes, the matched batches, the forward swap, and margins at the
proposed cutoff. The external pilot `oph_janus_balance_residuals_pilot.py` has
SHA-256 `0f6404d4c99d2563d00d07acbd21e86913a170b35255c314d2d2548bfa46441a`.
The reproduction and its tests use the published totals. Their results will
be compared with the exposed exploratory counts and margins.

The campaigns, ordered settings, decoder and reader conventions come from
the upstream [experiment](README.md), [plan](PLAN.md) and
[derivation](DERIVATION.md) at commit
`17255a01a7001260e9dfeeec47b0d6a156e7e788`. Both remote main branches
point to this commit at setup. Janus Balance is a separate experimental law.
The result concerns the simulated openings observed on its Level 0 screen.

| Source | Homes per direction in a book | SHA-256 |
|---|---|---|
| [Initial](erasure.json) | 5, 5, 5, 5 | `de2a2fb0bbecef9c3c52da6ef8d1075c813629ac91bb6f7e55f0b98e41833e42` |
| [Strong](strong.json) | 17, 1, 1, 1 | `a2872c2b82b587d040ce50cb0a366d3ba96a1d1cb6dafaff526bdb2fbd452aca` |

Validate the native atlas, 14 ordered blocks per campaign, batch labels 0
and 1, positive requests at ports 0, 1, 4, 5, 8 and 9 followed by
`(0, -1)`, 64 books per block, disjoint ordered seed ranges across both
campaigns, digest presence and integer nonnegative totals of the right
length summing to 1,280. Pin the source bytes separately from the shape
checks. Receivers 0 and 13 agree on the same first reports. Each author
contributes once per book. Audit of the underlying books is inherited
from the campaigns.

## Fixed comparisons

For each campaign use matched 0 to 0 and 1 to 1, and the forward swap
0 to 1. Take every group of three and five of the six sharp settings.
For each group compare every omitted sharp contrast and each of the
three ordered joint frequencies. There are 144 residuals per comparison
and 864 in the single family, of which 576 are matched. The held reading
enters only the comparison. Restrict prediction to the available sharp
totals and the published coefficients. Keep the two outlet orientations
and the offsets (5, 5, 6)/16. Combine same-input terms in the third
joint row before computing its norm. Use the signed prediction minus
target, with the prediction left untruncated.

Condition on the compositions and their assignment to homes. Inspect the
opening request, the private draws and the forwarding paths. Under the
independent ideal-ticket hypothesis for distinct openings, a permutation
of the same preparation leaves each detector's mean over the block
fixed. Check the exact matched expectation on every native direction,
then use linearity for the compositions. Suspend the family guarantee
if the needed independence does not follow under this model. The seeded
generator supplies replays of the archived books.

Fix nominal family alpha at 0.05 and sample size per block at 1,280. Write
the residual as R = b + w·X − Y. Set h = 2 for a held sharp contrast and
h = 1 for a joint frequency. Each joint residual uses one indicator. Use
V = 4 sum(w²) + h² and T = 2nR²/V. The primary two-sided Hoeffding rule
rejects exactly when T > log(34560). The union bound uses all 864
comparisons and permits dependence between residuals. Count a group once
when any output rejects. A swap tests zero mean for the specified reading.
A non-rejection is compatibility at this resolution. Report sharp and
joint counts separately. All coverage claims are conditional under the
fixed family and exclude prior method exploration.

Replay the published rule per campaign with radius
(2 sum(|w|) + h) sqrt(log(720)/(2n)). Also report the same propagated rule
with log(1440) to control for the common family budget across both
campaigns. Report decisions and radius ratios for both comparisons with
the direct rule. Replay the historical damage and untouched controls via
the upstream decoder. Use exact field arithmetic for each residual,
norm and squared test statistic. Bound each log by rational series and
refine ambiguous decisions. An unresolved comparison blocks its claim.
Decimal displays have no role in the decisions.

## Independent checks and failure criteria

Rebuild the Gram table from the oriented native faces and their port
correspondence. Solve the triple minors directly and derive the
five-detector row from the tight-frame identity. Verify all 864
identifiers, signed residuals, norms, and decisions with a separate
implementation. Verify the outlet offsets, opposite orientation of the
second outlet, normalization and expected matched predictions over all
twelve exact directions against the compiled menu. Keep model directions
and preparation labels out of the statistical coefficients.

Exercise both sides of each cutoff. Reject invalid detector subsets and
invalid block metadata. Mutate the second outlet sign, either variance
contribution, h and the effective sample size. Remove or reorder blocks
and duplicate a group. Check intermediate values even if the final
counts agree. Custody ambiguity, a held-input leak or an unresolved oracle
disagreement invalidates the affected conclusion. Preserve every negative
result and report differences from the pilot at the fixed threshold.

Generate the compact receipt from the two input files, export the full
rows on request and verify deterministic replay. Run the new tests
without generating books. Replay the existing package and repository
checks and compare failures to the clean base. Preserve the law, menu,
decoder, corruption test, receipts and physical status boundaries.

A future confirmation needs unopened tickets with disjoint seed ranges
and a frozen allocation, direction of change, family, cutoff and success
rule. One proposed criterion is zero matched rejections and a strict
gain over the published rule on the weak swap at each group size.
Archive all outcomes. These archives provide the retrospective test.
