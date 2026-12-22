# When opposite writings give 1 the same bill

22 December 2026 · Duet L0 · 1 and 2a · OW-20

**Observer 1 can distinguish two equal endpoint bills and predict the
credit paid to the travelling sign at 2.** Adding the recorded releases
and a final survey gives the static contrast $s/12$ on both schedules.
The phase measurement itself changes when the repair is made earlier.

[Phase calculation](phase_credit.py) · [Tag probabilities](phase_credit.json) ·
[Static calculation](phase_static.py) · [Survey records](phase_static.json)

## 2a · A single intervening face

Use the [coherent preparation](../settled/PHASE.md) with writer sign $s$ at 2
and probe sign $t$ at 8. Repeat each setting through approval. Move
8–3–2, ask face 0 through approval, then finish at 1. Try paying 4,
the carrier at 2, or the receiving home 1. Compare with holding the
face until after cancellation. These are guided preparations. Each
participant counts every own ready answer, including a tick on a
partner refusal. Consecutive approvals share a participant.

The [blank](phase_credit.py) has singles at 2 and 0. In place of the
writer and the first part of its acknowledgement, transfer one reserve
half along 2–3–4. This leaves exactly the same prices before the final
acknowledgement 3–8. Both preparations have upper partners at every
fresh move. After 3–2 the five face prices in half units are
$(38,38,37,36,39)$ in both, with 2 carrying the probe.

Write $S=-\sum \sigma e$ along the moving route, with $\sigma=+1$
for increasing labels and $-1$ otherwise. Use the signed seam value
immediately before each move. **The reader recovers $S$ without
seeing those values.** To predict its answer, the first two crossings
are blank and the face circulation in the chosen orientation is
$2s+t$. Exactly when $s=t$, approval releases one whole unit and
clears the final link. Thus $S=0$ for a release and $S=s$ otherwise.
With faces held, $S=s$ in both arms.

At 1 use the native tag 0 minus tag 3 score. As in the [held
test](../settled/PHASE.md), make two launches with relative phases $1,i$ and
combine the means as $Z=X_1-iX_i$. Let $Z_0$ denote the corresponding
blank. Through the face approval the carrier filters are identical.
At the last comparison keep trials with approval on its first offer.
Each carrier ready amplitude is independent of its price up to a
common scalar. The upper partner also contributes a scalar. These
cancel upon conditioning, separately for each setting. The native
turns and the work meter preserve the two blocks, so the independent
[calibration](../RETURN_CALIBRATION.md) predicts

$$
Z_s/Z_0=\exp(i\theta S),\qquad \theta=5/18.
$$

The fraction retained is .1160 to .1237. All earlier retries count.
Paying 4 gives the same identity with every final retry retained.

## 2a · Can the reader keep every trial?

The five-party face response includes the repeated failed questions.
Home 3 was read on becoming single. Its phase-0 and phase-3 outcomes
have equal ground and upper weights. Its phase-4 outcome is upper.
Because home 3 participates only in diagonal filters before being
discarded, mix its two **complete** retry maps in those proportions.
Redrawing its score at every refusal would change the response.
The calculation sums all 32 native readiness words for one face
attempt per score and resums failures entry by entry. The remaining
steps use the [native comparison maps](../settled/PHASE.md#summing-every-wait).
Every work and phase answer after writer preparation is included.

| Face recipient | Angle of $Z_+/Z_-$ for $t=+1$ | For $t=-1$ |
| --- | ---: | ---: |
| 4 | .277778 | .277778 |
| 2 | .277653 | .277912 |
| 1 | .251083 | .304138 |

Paying 1 changes the retry response most. Read
$S=\operatorname{round}(\arg(Z_s/Z_0)/\theta)$ for each writing
separately. In all tested arms the raw angle differs from $\theta S$
by less than .027 and each contrast modulus exceeds .0389.
Absolute errors up to .001 in each raw score and .005 radians in
the calibration still separate the nearest integer because

$$
.027+2\arcsin(\sqrt{2}\cdot.001/.0389)+1.5(.005)<5/36 .
$$

These are resolution requirements on calculated probabilities.
No sampling precision is claimed.

Read $B$ as 8's price before departure minus 1's after cancellation,
in half units. A route of $\ell$ moves through its first strict stop
costs the carrier $\ell-2+2tS$ before credits. The predicted credit

$$
C=\ell-2+2tS-B
$$

matches the withheld local record. With 2 named as payee, **both**
writer signs give $B=-1$. In the release arm $C=2$ and in the
other $C=0$. The phase alone reads the signed integral. Locating a
credit here uses the single opportunity for payment. Multiple
intermediate payments could give the same total.

## 1 and 2a · Recovering the static contrast

After strict cancellation ask face 0, then complete a quiet survey
in order 0, 1, 5, 4, 2, 3, 9, 8, 6, 7, 10, 11. Each comparison
overlaps the preceding one. Record the sum $R$ of releases in whole
units since launch, including this cleanup. Let $f$ contain the last
signed face contrasts, oriented oppositely across shared edges.
For pentagon adjacency $A$ the [independent closed trips](README.md#1--calibrating-the-subtraction)
give the work in closed turns

$$
J(f)=(16\|f\|^2+\|(3I+A)f\|^2)/120.
$$

The verifier checks that multiplying the numerator matrix by the face
Laplacian gives 120 times the projection off constants. This recovers
the squared norm of the cycle component because the face columns
span the divergence-free space. A moving step adds $1-2t\sigma e$
to the squared seam sum. A release subtracts its amount. Therefore
$U_t=\ell+2tS_t-R_t-J(f_t)$ equals the final gradient work less
the initial squared seam sum. The latter cancels between directions.
This reader uses terminal phases, release amounts and final local
face reports. It has no input for the endpoint bill.

| $s=+1$ | $S_+$ | $S_-$ | $R_+$ | $R_-$ | $J_+$ | $J_-$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Held | 1 | 1 | 3 | 0 | 28/15 | 6/5 |
| Intervening | 0 | 1 | 1 | 0 | 28/15 | 6/5 |

For both schedules and all tested payees, $(U_+-U_-)/4=s/12$.
This matches the independent [neutral pulse](../settled/PHASE.md) prediction
with the sign convention $S=-I$. An uncorrected phase or endpoint
comparison fails this test. This is a finite work comparison with
supplied routes. Physical distance, free response and a coupling in
physical units remain open.

## Independent control without matching the partner prices

On a simple route with fresh upper partners and intervening faces,
select no waits by the carrier and fix its own ready count at each
home through departure. A blank can match these counts by requiring
partner-only refusals of the next move in place of the extra face
contacts. Conditional on this word, each carrier filter is the same
up to a scalar and the ordered turns agree. For a fixed signed
integral within each arm, the terminal quotient again reads its
difference modulo $2\pi/\theta$ when visibility is nonzero.
This argument requires feasible moves and no other hand turns
at the carrier. It gives no lower bound on the selection rate.

The separate check uses counts 2, 1, 2 at 8, 3, 2 including 3–8.
The blank omits the writer and preparatory reserve matching, and
1 refuses once as 2 answers ready. Retain phase 4 at both odd
singles in this control. The result agrees for every sign pair.
The written arms retain only about 1.2 per million prepared trials.

Run from the repository root in order.

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.calorimeter.phase_credit
.venv/bin/python -B -m model.candidate_laws.duet.openwave.calorimeter.phase_static
~~~
