# Is the field ruler a projection of the colour ruler?

**The counts pass a scaled projection test at holder 4.** Withhold the colour comparison between 3 and 5. The other five pairs predict its squared range below 2.899 in both orientations. The measured values are 2.89490 and 2.89449. The stopped field gives 3. Reversing a single colour turn breaks the test before revealing 35.

[Decoder](spoke_projection.py) · [Results](spoke_projection.json) · [Independent checks](test_spoke_projection.py)

## 2a · What the two teams can compare

Reuse [the simulated sign counts](spoke_trial.json) and [the stopped field responses](guide_scale.json) from Level 202 r13952, entry 1235, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Origin 4 faces tips 3, 5, X. Use the [idle and mixed sign means](spoke_trial.md) on each route, taking pairs in order 435X, then separately in reverse. Decode each colour square as \((9-15y/r)/4\). The field team uses the [self response at 4](guide_scale.md), which matches 6 after normalization by the diagonal. Treat the simulated field matrix as exact. Neither reader needs bearings. This is a retrospective holdout on the deposited records.

Write \(d_i=s_{4i}\), \(C_{ij}=(d_i+d_j-s_{ij})/2\), and \(F=(3I-kk^T)/2\), where k is the column of three ones. C and F are the colour and field Gram matrices. If C is positive definite and F has rank two, the general test for orthogonal projection with one common scale is

\[
 h=Ck/\sqrt{k^T C k},\qquad P=C-hh^T=aF,\qquad a>0,
\]

using any nonzero k spanning the kernel of F. Indeed if the rows of X are the reconstructed colour arms, the removed normal must be parallel to \(X^T k\). Its signed heights are h up to overall sign. Conversely the displayed equality gives the projected arms up to a planar isometry. The squared scale a is unique by the trace. Rank-deficient C can lose normal identification. Allowing an arbitrary linear map from three independent arms to two dimensions removes the test.

## Predicting 35 without equal heights

Use the simultaneous ±.0002 sign allowance from [the trial](spoke_trial.md). Take the four corners of each ratio box. With contact registration fixed and the projection hypothesis,

\[
 d_i=a+h_i^2,\qquad s_{ij}=3a+(h_i-h_j)^2 .
\]

For each i in 3,5 the upper bound on \(s_{iX}/3\) is less than the lower bound on \(m=\min(d_i,d_X)\). Opposite signs would imply \(s_{iX}\ge 3a+4(m-a)\ge 3m\). Hence all three signs agree. The height difference squared is bounded by \((d_i-d_X)^2/[4(m-a)]\) by factoring the difference of squares. Use \(a\le s_{iX}/3\) in this denominator, intersect the resulting bounds on a, then apply the same difference bound to 35.

| Orientation | a before 35 | Predicted 35 | Observed 35 with sampling allowance |
|---|---|---|---|
| Forward | [.96376,.96616] | [2.89129,2.89861] | [2.88787,2.90195] |
| Reverse | [.96354,.96594] | [2.89063,2.89793] | [2.89097,2.89801] |

Bounds round outwards. Both 35 intervals exclude an unscaled field square of 3. Substituting the reversed X turn on X→3 alone gives [1.09693,1.11261], incompatible with the scale from X→5.

**All six readings.** At \(a=\mathrm{tr}(P)/3\), the maximum absolute entry of \(P-aF\) is .000255 or less. Sampling can obscure larger residuals. The arm and tip errors are below .0021 and .0071 respectively, so the Gram operator error is below \(e=.0134\) by row sums. Each measured C has least eigenvalue above .104. Write \(n=k/\sqrt3\). For a unit x perpendicular to n, \(x^TPx\) minimizes \((x+t n)^TC(x+t n)\) over t. The measured cross term \(|x^TCn|\) is below .001 by the standard deviation of the row sums. Thus in either the measured or true minimum, \(|t|\le(.001+e)/(.104-e)\). Evaluating at both minimizers bounds the operator error on P by \(e(1+t_{\max}^2)<.0138\). Removing the planar mean eigenvalue cannot increase this bound in two dimensions. Exact equality is compatible with the counts, not resolved by them.

## 2b · Predictions requiring transport

The **extra** unit-arm hypothesis \(d_i=1\) gives equal heights up to common sign. Then any a in the exact intersection of the six tip boxes divided by three gives a common witness, since every arm box contains one. The intersection runs from .963812 to .965933 approximately. Assume further that the same colour axes transport additively by the field slot matches with alternating signs. The normal component then alternates between two levels. For a pair with planar square f,

\[
 s_{\rm colour}=a f+(1-a)\,\mathbf1_{\rm different\ levels}.
\]

The [receipt](spoke_projection.json) predicts squares 13, 25, 14, 15, 16 near 2.894, 3.894, 6.789, 8.683, 15.472. A [separate booked comparison](../row_26/survey_marks.md) returns all five on this convention and tests its extension to four side branches. For a localized terminal drawn from a shared distribution the difference of mean squares, colour minus a times field, divided by \(1-a\), predicts the fraction in the opposite layer. This amplifies absolute errors about 28-fold. It requires the same terminal populations and does not apply to squares of mean positions. Neither a common proper length nor a response to the live neutral launch follows from this projection.
