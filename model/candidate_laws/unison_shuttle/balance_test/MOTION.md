# Do both signs move differently at the same assigned contact?

**Shuttle fixes the conditional first-move probability at one
half.** Across the six deliveries we counted 71,481 moves and
71,639 stays. Both signs agree with that prediction at the
resolution of the exposure test. The [earlier preference for
one outlet](../relays/HELD.md) concerns which contact happens
first. This test asks what happens once the choice is fixed.

[Plan](MOTION_PLAN.md) · [Receiver 1279](motion.py) ·
[Receiver 0](motion_audit.py) ·
[All intervals, counts and seals](motion.json) ·
[Independent checks](motion_test.py)

## 1 · The reported opportunities

Use six ordinary neutral Shuttle L3 settlements, without a new
intervention. Home 1279 reads the shared active reports at its
seal. A separate delivery to home 0 gave identical trial digests
and numerical summaries on every sphere. This checks agreement
on the same events with the same scoring code. It adds no
independent trials. The table uses local labels $t=2,\ldots,T$ including
terminal results. A label counts $\pi/(6\log3)$ on its
origin's reference. Comparing adjacent active labels requires
no measured optical distance or synchronization of clock
origins.

For each trial take $U_i(t-1)$ from [the hand
comparison](../journeys/HAND.md). Square the opening averages
$Y$ and average over the three incident edges and up to eight
labels ending at $t-2$. Subtract the known variance 3 and
clip below at zero, then use $U=u/(3+u)$ with zero for empty
history. Reversing every electric reading leaves this predictor
unchanged. Squaring, clipping and scaling give a noisy proxy.
No independent calibration identifies it with mass density,
energy or a gravitational potential.

### 2a · Moving or staying

Take every contact first at both homes with a double $(q=+1)$
or vacancy $(q=-1)$ at $i$ and a single at $j$. Both incoming
loads are known before either home uses a fresh offer. Set
$F=U_j-U_i$. Hold the actual appointment order fixed, including
low priority. Score $y=+1$ when the discrepancy moves and
$y=-1$ when it stays. Keep every sign regardless of later
exchanges, loss of identity or settlement. Nine eligible
contacts were on terminal labels.

Let $s=+1$ when the lower address wins the spare and $-1$
otherwise. Write $\sigma_{ij}=+1$ when $i<j$ and $-1$
otherwise. The split gives the exact equivalence

$$
y=+1 \iff s=-q\sigma_{ij}.
$$

The mirrored appointment words agree at both endpoints in
all 143,120 comparisons. The opposite sign predicts the wrong
outcome on every trial. This checks sensitivity to the split.
It uses the recorded offer order and earns no separate forecast.

**Finite implication.** In [Shuttle](../law.py) the priorities
use earlier closes. Each fresh offer pair adds independent,
identically distributed Gaussian errors to a common reading.
Under this ideal-error model, conditional on the past and
posted order, the two rankings are
equiprobable, independently across these edges. Thus every
predictable exposure, with either sign of charge, gives
$\Pr(y=+1)=1/2$ on this domain. More generally, for frozen
incoming loads and posted order the successive contact words
are fixed by the fresh signs alone. This follows by applying
the split at each appointment to the loads left by its
predecessors. Induction over the appointment order leaves no
other direct input to movement within the write. Conditioning
on later survival or future schedules could select those signs.

### 2a · Does the guide have an extra directional term?

In a separate test take every signed $i$ surrounded by singles
through two contacts after the transfers at $t-1$. This
eligibility precedes the closing errors. Choose its two
lowest-addressed incident edges before reading their guides.
Call their other endpoints $j,k$ in that order. Set
$F=U_j-U_k$ and define the oriented difference

$$
D(X)=q(\sigma_{ij}X_{ij}-\sigma_{ik}X_{ik}).
$$

Because both priorities subtract the same half unit, the sign
of $D(C_{t-1})$ orders these two contacts. It agrees on all
140,338 pairs with no ties. Reversing the sign fails on all
pairs. Keep both directions, the third competitor, negative
priorities and all eventual outcomes, including six terminal
comparisons.

The response is $r=D(C_{t-1})-D(Y_t)$. The two reports use
the same updated electric signal under the calibrated law.
Their independent errors have variance 3 per edge and report.
Disjoint stars use different edges. Thus, before the guide
errors, the conditional baseline for $r$ is Gaussian with
mean zero and variance 12. This checks for an extra term in
the **guiding report relative to the following opening**.
An effect in both reports cancels. This comparison holds the
shared electric contribution fixed. It does not hold the
realized ranking fixed or test whether the shared field
steers appointments.

## 2b · What size of common effect could these observers resolve?

Compare a conditional movement probability
$\operatorname{logistic}(\beta F)$ with the measured first
moves. Separately compare a conditional mean $\beta F$ with
the paired guide residual, keeping the noise fixed. For the
respective models the cumulative log likelihood relative to
zero is

$$
L_M(b)=\sum\left[byF/2-\log\cosh(bF/2)\right],
\qquad
L_C(b)=\sum\left[bFr-b^2F^2/2\right]/12.
$$

Use one series per sign and one shared series for each
detector and history. The mixture for a candidate $\beta$ is
the mean of $\exp(L(b)-L(\beta))$ over the 21 [fixed
coefficients](MOTION_PLAN.md). Each conditional ratio has
expectation one under that candidate. Multiplying along a
history and stopping at consent gives expectation at most one.
This reasoning allows later opportunities to depend on earlier
readings. It never conditions on a final number of trials.
Predictor ties contribute one, covering 19,648 movement
opportunities and 13,025 guide pairs.

Retain each coefficient with log mixture below
$\log(3600)=8.189$. Across these 36 intervals the family
error allowance is 1% under the stated conditional models.
The table intersects the two sign-specific intervals and
the shared one within each panel, assuming a common slope.
The detectors use different coefficients and units. The
probability column evaluates the model at $F=1$, a limiting
contrast beyond finite observations. All displayed bounds
are rounded outwards.

| Start | Double moves / trials | Vacancy moves / trials | Movement slope | Probability at unit contrast | Guide pairs | Guide slope |
|---|---:|---:|---:|---:|---:|---:|
| 717002 | 6,943/14,046 | 6,951/14,053 | [−0.180, 0.321] | [0.455, 0.580] | 28,326 | [−0.324, 0.415] |
| 818010 | 1,601/3,208 | 1,575/3,171 | [−0.652, 0.544] | [0.342, 0.633] | 6,099 | [−1.058, 0.736] |
| 919006 | 3,518/6,994 | 3,473/6,982 | [−0.476, 0.319] | [0.383, 0.579] | 13,912 | [−0.642, 0.485] |
| 1020040 | 5,812/11,672 | 5,833/11,648 | [−0.126, 0.499] | [0.468, 0.623] | 23,305 | [−0.367, 0.466] |
| 1130007 | 13,273/26,355 | 13,068/26,143 | [−0.176, 0.191] | [0.456, 0.548] | 49,686 | [−0.245, 0.249] |
| 1240030 | 4,677/9,440 | 4,757/9,408 | [−0.293, 0.369] | [0.427, 0.592] | 19,010 | [−0.483, 0.444] |

All intervals include zero. The largest log mixture at zero
is 1.28 rounded up. These are follow-ups on known histories.
Other parameterizations, a source changing the common field,
or an effective geometry changing how the same movements are
read remain open. Connecting the [clock tests](PLAN.md) and
these measurements to gravity requires a source calibration
and an implication for both kinds of readings.

## Replay

Run from the repository root with the original pinned releases.
The receipt includes the seal and the SHA-256 of each ordered
trial table. Trial columns are the tuples returned by `samples`,
concatenated as little-endian binary64. The smaller offline tests
use the [earlier first-contact extracts](../relays/receipts.json)
and [charge records](../journeys/survey.json) where available.
They also check synthetic shifts and reversals for sensitivity.
Only recorded trials enter the table.

~~~sh
p=model.candidate_laws.unison_shuttle.balance_test
python -m "$p.motion" ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007,1240030}
python -m "$p.motion_audit" ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007,1240030}
python -m pytest -q model/candidate_laws/unison_shuttle/balance_test/motion_test.py
~~~
