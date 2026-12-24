# What can an observer read from three directions?

**Homes 0 and 319 can read 11 of 12 concealed choices after
comparing records.** They compress the measurements into one vector
per sphere. Each vector has three components in the slow band of
the icosahedron. Using each home's own loop meters gives much less
information. One observer has access to one history. The count
across histories describes a test of the reader.

**The same three numbers retain the missed sign.** In a
[follow-up](#can-the-same-vector-recover-the-missed-sign)
the receivers compare the vector with its eight predicted
means. All four recorded words rank first. This comparison
was chosen after seeing the error.

**Does the signal use all three directions?** In a separate test,
three settlements resolve a response of rank three. The fourth is
inconclusive. A curved screen can carry this entire signal. Its
three angular components leave physical depth open.

[Settlements](manifest.json) · [Hidden choices](sky_word.py)
· [Scores and vectors](sky_word.json) · [Independent check](test_sky_word.py)
· [Timing the rise](SPREAD_TIME.md) · [Replay](README.md#replay)

## 1 · What stays fixed

Use the four complete 320-home [Spindle deliveries](README.md).
They settle after 165, 87, 66 and 44 active writes respectively.
Both receivers verify the receipts. Count a corner report once
even if several homes or deliveries carry it. The analogue reports
also occur in Loom on these bookings. The two analyses share data.

A launch is a comparison at an odd total on one contact. Its
random sign determines which end receives an extra unit.
Use [compensated choices](../unison_loom/LATE_SIGNAL.md).
Reversing one sign changes its gain by one unit and the gain
on the next visit by the opposite amount. The endpoints recover
their previous loads, the other gains stay fixed and the stopping
decision stays fixed. An induced matching keeps decisions in each
block independent of each other's changes. The first altered loop
reading can occur one write after the decision. The launch sign
here comes from a comparison of two openings. The hand has its
own binary detector.

Both analyses use actual measurements of four loop components
per corner. Conditional on settings and gains, the calibrated
noise is independent Gaussian with variance 3 per component.
Predictions use the [ring calculation](../unison_loom/READER.md).
They use no hand outcomes, random seeds or saved field values.
This instrument needs a detailed response model. The questions
concern what the measurements add given that model.

## 2a · Can the receivers predict the signs before disclosure?

Use the [three slow directions](../unison_loom/CARRIER.md).
Build the incidence matrix $C$ of coherently oriented loops from
the received contact addresses. Take the first positive cluster of
$C^TC$ with mass equal to degree divided by six. Normalize the
three entries at each corner to a unit vector $v_j$. Its axes can
rotate together. A source direction $a_i$ is the normalized sum
of the two endpoint vectors. No round metric or source range
enters this comparison.

Among the eligible decisions through write 8, choose the triple
whose three directions have largest smallest singular value,
rounded to eight places, taking the first tie. This favours
independent directions. Withhold all three signs, the affected
transaction words and every other answer that might disclose
them. Use the common gain table obtained by moving all three
choices to bit zero. The [test](test_sky_word.py) rebuilds all
eight ledgers in each of two service orders. For each ledger the
concealment returns the same table, first opening settings, source
contacts, windows and directions.

For each possible sign word $s$ predict the four-vector $p_s$
at each report. At that report form **one common axis** for all
eight answers. Project

$$
\tfrac18\sum_{s\in\{-1,1\}^3}(s_1+s_2+s_3)p_s
$$

perpendicular to the mean of the eight forecasts and normalize
to unit length. Call it $u_{tj}$. The receiver then reads
$x_{tj}=u_{tj}\cdot Y_{tj}$ from the actual reported vector $Y$.
No mean or simulated alternative is subtracted from the answer.

Remove all six incident corners. Keep the common part of lags
16 through 35 after the first possibly changed reading for each
decision. That first label is $k+1$ for a decision on write $k$.
Over the remaining 156 corners form one vector and predict
each sign from the corresponding projection,

$$
M=\sum_{t,j} x_{tj}(v_j-\bar v),\qquad
\widehat s_i=\operatorname{sign}(a_i\cdot M).
$$

Here $\bar v$ averages the 156 directions. The vector is sensitive to
angular variation. Adding a common value to all 156 scalars at
a given write leaves it unchanged.

| Settlement | Decision writes | Contact numbers | Reports used | Predicted | Recorded |
|---|---|---|---|---|---|
| L2-6093 | 2, 4, 8 | 15, 472, 282 | 25–38 | 101 | 101 |
| L2-7093 | 2, 4, 8 | 156, 94, 21 | 25–38 | 010 | 010 |
| L2-8093 | 2, 2, 8 | 470, 136, 164 | 25–38 | 010 | 011 |
| L2-9093 | 6, 6, 8 | 292, 476, 266 | 25–42 | 001 | 001 |

One denotes positive. On 8093 the last projection was −94.80.
The reader gets that bit wrong. Rank words by
$M\cdot\sum_i s_i a_i$, adding scores across preparations.
Under independence of the reports from the hidden choices
given the disclosed settings, all $8^4$ assignments have equal
probability. Two score at least as high as the recorded words.
This is a conditional assignment test under the ideal fair
comparison law. The coordinates of the possible launches are
known. The withheld answers are their signs.

## 2b · What if they only use their own meters?

Keep the same calibration and centre the directions over the
same 156 corners. Change just which terms enter $M$. In one
control each home uses the three corner reports in its own
journal. In another, assign each corner to the nearer of the
two normalized home directions in the slow band. Use the sum
of a home's three vectors for its direction before normalization.
Round the difference of dot products to ten places and assign
ties to 0. These two disjoint sets contribute to the full vector.

| Reports | Rank on 6093 | 7093 | 8093 | 9093 | Joint rank of 4,096 |
|---|---:|---:|---:|---:|---:|
| All remote corners | 1 | 1 | 2 | 1 | 2 |
| Portion nearer 0 | 1 | 1 | 3 | 2 | 27 |
| Portion nearer 319 | 1 | 1 | 2 | 1 | 2 |
| Home 0's own three | 1 | 6 | 1 | 5 | 132 |
| Home 319's own three | 1 | 3 | 5 | 3 | 368 |

The two homes agree on the delivered data. They can each recover
the full vector after delivery. Even the local test uses other
homes' disclosed settings. The five tests overlap. They give
no five independent replications.

## Can the same vector recover the missed sign?

**Yes, with the full response calibration.** On 8093 the linear
rule for contact 164 predicts a positive sign when the last
projection is positive. For the recorded word 011 the expected
projection is actually **−31.52** with noise standard deviation
46.56. The ideal linear reader would choose the wrong sign about
75% of the time for this word. Merely reducing the noise would
make this error more likely.

Keep the detector selection, time window, axis and measured
vector $M$ exactly as before. For each candidate word $s$,
apply the same linear reader to its forecast to get $m_s$.
With $N$ report dates, define the covariance and score

$$
\Sigma=3N\sum_j(v_j-\bar v)(v_j-\bar v)^T,\qquad
\ell_s=-\tfrac12(M-m_s)^T\Sigma^{-1}(M-m_s).
$$

The covariance follows from the independent unit projections
and the meter variance. This asks which joint pattern of
signs would predict what was measured. The answer to a single
projection can depend on all three signs. The full meter
control scores each complete four-component report directly.

| Sphere | Highest scoring word | Recorded word's lead using three numbers | Lead using every quadrature |
|---|---|---:|---:|
| 6093 | 101 | 22.39 | 146.02 |
| 7093 | 010 | 1.22 | 91.56 |
| 8093 | 011 | 14.45 | 226.78 |
| 9093 | 001 | 4.43 | 199.76 |

The leads are differences of natural log likelihood. The
compressed comparison has a small margin on 7093. Its combined
rank is first of 4,096. This is a diagnostic on familiar data,
chosen because of the 8093 miss. It gives no fresh significance
claim. The three numbers require a calibrated analyser and
the eight means require the full conditional prediction.
Three coordinates alone do not specify how a signal travels.

To reproduce both columns run this from the repository root.
The prediction of each word uses the same axis. The recorded
answer only selects which score to report.

~~~python
import json
import numpy as np
from model.candidate_laws.unison_spindle import sky_word as sky

book = json.loads((sky.HERE / 'manifest.json').read_bytes())
for key, row in book.items():
    if not key.startswith('L2'):
        continue
    info, tape, _ = sky.rt.receive(key, row['receipts'])
    p, answer = sky.conceal(info, tape['lo'] - tape['hi'])
    F = np.stack(list(sky.templates(p)))
    Y = tape['rate'][p['window'], p['remote']]
    data = sky.analyse(p, F, Y)
    means = np.array([sky.analyse(p, F, y)['moment'] for y in F])
    residual = (means - data['moment']).T
    L = np.linalg.cholesky(data['covariance'])
    vector = -np.sum(np.linalg.solve(L, residual)**2, axis=0)/2
    full = -np.sum((F-Y)**2, axis=(1, 2, 3))/6
    for scores in (vector, full):
        lead = scores[answer] - np.max(np.delete(scores, answer))
        print(key, format(scores.argmax(), '03b'), round(lead, 2))
~~~

## 2a · Could the response lie in a plane?

Use [65 launches](SPREAD_TIME.md) and a different, signed
measurement $x$. For this test the sign is disclosed. Use
lags 16 through 35 where available. For each launch omit
its two incident corners. At these lags all other corners are
eligible. Centre their slow directions separately for each
launch. Write $a$ for the source direction and $b$ for the
centred receiver direction. Average over the $N$ terms and form

$$
S=N^{-1}\sum aa^T,\qquad
T=N^{-1}\sum (S^{-1/2}a)\,b^T x .
$$

The invertible factor on the left accounts for uneven coverage
of source directions. An angularly constant signal at each lag
and source contributes zero. The three available columns alone
cannot establish rank three.

| History | Terms | Distinct four-component reports | Smallest singular value | Noise bound | Upper tail for a plane |
|---|---:|---:|---:|---:|---:|
| 6093 | 50,240 | 6,156 | 0.03192 | 0.00525 | $4.78\times10^{-8}$ |
| 7093 | 50,240 | 6,156 | 0.04037 | 0.00514 | $2.47\times10^{-13}$ |
| 8093 | 63,360 | 6,156 | 0.04181 | 0.00473 | $8.05\times10^{-17}$ |
| 9093 | 23,680 | 4,204 | 0.01924 | 0.00714 | 0.0639 |

For the nine entries of $T$, add all coefficients on each
original quadrature before forming the noise covariance. Let
$\sigma^2$ be its largest eigenvalue. If the conditional mean
has rank at most two, some fixed unit vector $q$ is in its
kernel. Then $Tq$ is centred Gaussian with covariance bounded
by $\sigma^2 I_3$. Since the smallest singular value is at most
$\|Tq\|$, its squared ratio to $\sigma$ has upper tails bounded
by those of $\chi^2_3$. This allows any unknown plane. The first
three pass a four-comparison correction. The transverse control
has upper tails above 0.98 in all four. An independent calculation
centres each panel directly and uses Cholesky factors.

[Reader](spread.py) · [Matrices and controls](spread_time.json)
· [Checks](test_spread.py)

These comparisons are retrospective on previously studied
histories. The bounds concern the named comparisons and
conditional meter errors. They do not account for every past
choice of reader. The three directions describe variation
across the observer's measured sky. A radial ruler requires
an additional observable.
