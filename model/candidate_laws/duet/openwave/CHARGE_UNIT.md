# What is the smallest signal two work records can share?

**A mean of half a unit and a phase of half a turn increment can
coexist with exclusively whole passages.** Observers can tell the
difference. They can use the earlier payment for writing the signal,
the threshold for a later crossing, or the amplitude of a phase
measurement at a third home.

On the same matched histories the smallest nonzero signal consistent
with two work measurements is one, even allowing a real-valued signal
in the inference. The result depends on the resolution of the reserve
payments and the quadratic work law. A charge unit in nature still
needs an independent physical identification.

[Calculation](charge_unit.py) · [Receipt](charge_unit.json) ·
[Duet](../SPEC.md). From the repository root run
`python -m model.candidate_laws.duet.openwave.charge_unit`.

## 1 · A test that does not read the load alphabet

Track a single contact from a blank opening. Let $A$ be the cumulative
debit on that contact from earlier passages. Let $B$ be the next debit,
for a calibrated probe of orientation $t=+1$ or $-1$. For each passage
subtract the two outgoing reserves from the two incoming reserves.
Count each joint comparison once. Keep the balancing transfers separate.
The blank crossing sets the work unit, and the sign is conventional.

Suppose that the contact admits a real signal $x$, with these two
readings in the calibrated units,

$$
 A=x^2,\qquad B=(x+t)^2-x^2=1+2tx .
$$

These relations have a direct test, $4A=(B-1)^2$. They use a
quadratic price and the same additive response for the probe as for
the writer. They do not require integer $x$. In [Duet](../candidate.py)
they follow by telescoping the [crossing work](FIELD.md) when all
changes on this edge through the probe are odd movements. Exclude
intervening face rewrites and strict repairs on this edge. The sign
convention here counts positive passage from 2 to 3 as $+1$.

**Payment constraint.** Each participant can compare its incoming
reserve with the reserve carried to the other endpoint. Both debits
must agree and each is an integer number of halves. Thus both $A$
and $B$ are integers. Then $2x$ is integral and its square is divisible
by four, so **$x$ is integral**. This argument allows many previous
deposits and refunds. It applies separately to each tested contact.
For an isolated transfer between two such readings its change is
also integral. Both unit signs occur below.

Each premise matters. A proposed half signal could give $B=2$ but
would need $A=1/4$, an eighth at each end. A proposed $\sqrt2$
could give $A=2$ but would need the incompatible $B=1+2\sqrt2$ for
a positive probe. The receipt also gives the predictions with finer
reserves, retaining half-step threshold scans and continuous phase
coupling. These are alternative detector predictions. No fractional
carrier was inserted into Duet.

## 2a · Four readings along the same history

Use the [circuit](LOOP.md) and its two supplied preparations at 0.
Home 9 starts the writer, 0 the probe and 6 its opposite. Open every
reserve at 19 except 0 at 4. Use both probe signs. The zero reference
takes the writer via 9–18–8. A single passage uses 9–2–3–8. For two
append 8–18–9–2–3–8. Keep the face-7 question with only 18 waiting
to preserve the written trail. Record $A$ on 2–3 alone.

The probe takes 0–1–2–3–4–0. Its reserve reaches 3 at 2.
Before its crossing to 3 match five pairs of questions on 2–3.
Each pair consists of the moving load setting and a reserve question
from 3 to 2. For the first $k$ pairs require both ready, a refusal
on the load and a payment of one half. For the rest require 2 ready
and 3 waiting on both questions. Finally require both ready and
movement on the load setting. Test **all** $k=0,\ldots,5$ on each
preparation. Only one list per preparation passes. Observer 2 adds
ten ready ticks before this last attempt in every case.

Read $B$ on that movement. Match two half payments from 2 to 3,
finish the route, then cancel the probe on 0–6. Use the [same
matching rule and detector](LOOP.md#1--preparation-and-matching),
including work 3 and phase 4 on the newly received singles during
motion. All terminal work and phase answers enter. This final
comparison is tick three at 0 and tick one at 6. The receipt gives
ticks immediately beforehand at 0, 2, 3 and 6, in that order.
The matches have positive but very small probabilities of order
$10^{-67}$ to $10^{-51}$ per opening. These are calculations without
sampling.

| Signal from work | Earlier debits on 2–3 | $B$ for positive probe | First open reserve at 2 | $B$ for negative probe | First open reserve at 2 | Angle at 6, both probes |
|---:|---|---:|---:|---:|---:|---:|
| −2 | 1, 3 | −3 | 3 | 5 | 5.5 | −.555556 |
| −1 | 1 | −1 | 3 | 3 | 4.5 | −.277778 |
| 0 | none | 1 | 3.5 | 1 | 3.5 | 0 |
| 1 | 1 | 3 | 4.5 | −1 | 3 | .277778 |
| 2 | 1, 3 | 5 | 5.5 | −3 | 3 | .555556 |

The partner at 3 always has enough reserve. The predicted
minimum on the travelling side is $3+\max(0,B)/2$. The five pairs
leave the same sequence of ready filters on the travelling hand.
Neither refusal nor a partner's wait turns it. A change of reserve
multiplies a ready filter by a scalar. Thus the normalized phase
comparison of [the circuit](LOOP.md#2a--predict-the-last-answer-from-work)
still applies despite the different thresholds.

Write $Z=X_1-iX_i$, using the conditional differences
$X_u=P(0)-P(3)$ at 6 for the two initial rays
$(e_0+u e_3)/\sqrt2$. Use the [separate angle
calibration](RETURN_CALIBRATION.md) at 1, $\theta=0.277778\ldots$.
For either sign, divide by its own blank and predict

$$Z/Z_{\rm blank}=\exp(i\theta x),\qquad x=(B-1)/(2t).$$

The ten checks agree within $10^{-12}$. The two signs of the probe
reverse the work contrast while preserving the inferred link angle.
It measures the writer's signed trail. It does not establish that the
probe sign acts as an electric charge in both instruments.

## 2b · When a fractional average is real

Combine matched positive-probe records in fixed proportions $1-f$
blank and $f$ single positive deposit. These are stratified answers,
independent of the unequal match probabilities. The mean work gives
$(\bar B-1)/2=f$ while $\bar A=f$. More generally the excess
$\bar A-[(\bar B-1)/2]^2$ is exactly the variance of the signal.
A deterministic fractional signal would give zero excess.

**The smallest possible excess fixes the entire mixture.** For any
distribution of matched integer signals with mean $m+f$ where $m$
is integral and $0<f<1$, the pointwise inequality
$(x-m)(x-m-1)\ge0$ gives

$$\bar A-(m+f)^2\ \ge\ f(1-f).$$

Only the adjacent signals $m,m+1$ can attain the bound, and the mean
then fixes both weights. For the measured range the program checks
all two-point extreme mixtures at each of the two target means using
rational arithmetic. The inequality includes arbitrary larger passages.
On the calibrated circuit with the same two input weights across
strata, equality predicts even the normalized complex response,
$e^{im\theta}(1-f+f e^{i\theta})$, before inspecting the detector.

At $f=1/2$ the mean crossing bill is 2. The complex ratio
$(1+e^{i\theta})/2$ has exactly the angle $\theta/2$. But its
modulus is .990370, the earlier work excess is .25, and the
thresholds are 3.5 and 4.5. A fixed half predicts modulus one,
zero excess and threshold 4. At $f=1/3$ the measured modulus is
.991445 and excess $2/9$. The tests concern distributions of
records that preserve the matched writer and probe. A single
phase answer cannot identify a signal.

**OW-01 and OW-12.** This excludes a fractional value of the common
signal on these paired work records under the specified response.
The reserve lattice and equal sharing remain supplied. The two-pass
writer is one sign crossing twice. The [two-gate cut](SPLIT.md)
addresses simultaneous departures. The [whole-charge theorem](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L724)
needs the electric direction and colour neutrality, and
[descent](../../../../Lean/Screen/Z6Descent.lean#L73) needs realized
weights. A common shift of the [central generator](CURRENT.md)
is invisible. Neither a third on a constituent nor exclusion of all
isolated electric halves follows from these contact tests.
