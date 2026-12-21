# Can two local clocks predict a transfer?

**Home 6 has the same chance of a tick in two preparations.**
When home 15 shares the question, their coincidences reveal which
preparation stores more work. The difference predicts how often
6 will receive a moving sign from 0. The sign can be a vacancy or
a double. The clocks do not need the prices or the hand settings.

This result belongs to **Duet Shared**, an experimental change to
[Duet](../duet/README.md). Duet serves as a control. Its individual
tick probabilities on the same input agree exactly. Its coincidences
give a different prediction. The final law remains open.

[First contacts and flights](TRIALS.md) · [Rule](candidate.py) ·
[Clock comparison](calibrate.py) · [Return limits](bounds.py) ·
[Echo clocks](ECHO.md) · [Distances from return times](RANGES.md) ·
[Predicting a missing face](OUTSIDE.md) ·
[Testing the prediction after a strict repair](FACE.md) ·
[Work measured by a signed probe](JUNCTION.md) ·
[Which way the halves meet](RIM.md) ·
[What the second signature reveals](SIGNATURES.md) ·
[What one residence bit retains](RESIDENCE.md)

## What survives a change of instrument?

The [Duet work experiment](../duet/quantum/WORK_CLOCK.md)
compares the two holders before and after a hand changes homes.
Here the apparatus asks what can be learned when the individual
clock rates coincide, the path is unknown or the detector changes.
The [free return calculation](../duet/quantum/RETURNS.md)
explains why the choice of stopping event matters.

| Question | Comparison | Limit |
| --- | --- | --- |
| Does readiness determine a transfer? | [Change only the shared draw](TRIALS.md) and test flights with the individual rates held fixed. | Joint answers distinguish the laws. A traveller can accumulate arbitrarily many marks between two home ticks. |
| Can the clocks locate work? | [Withhold five homes](FACE.md) or [reverse the source](JUNCTION.md). | The signed prices explain a change of direction. A point prediction fails on changing the hands. |
| Which geometry predicts the destination? | [Change the launch depth](RIM.md) and compare the receiver with two clocks on the same journey. | Even at the same midpoint and with the same radial clock statistics, the receiving probabilities can differ. |

These are finite tests on the complete twenty homes. The end
of a booked preparation and the publication of local reports
are supplied where specified. No identification of proper time,
stress or particle mass follows from a reserve reading.

## 1 · What changes at a contact

Keep Duet's [local rules](../duet/SPEC.md) for all offers, payment,
hand exchange and receiving detectors. At a question shared by two
or five homes, draw **one** uniform number on $[0,1)$ for that
question. A home with $n=2(Q-3)$ spare halves takes part in the
readiness measurement if the draw is below

$$a(n)=\exp(-n/32).$$

A home that misses this test reports a wait and keeps its hand.
An admitted home uses the original readiness instrument at the
floor $Q=3$. The participants retain one admission bit each for
replay. The clock analysis discards these bits. Every opportunity
with a wait ends before the joint action. Funding and the work meter
use the real reserves. No common draw survives the contact.

For score $g$, the tick probability is
$a(n)\exp((g-3)/16)=\exp((g-Q)/16)$. This also holds after averaging
over an arbitrary incoming hand with its score weights. The ready
branch differs from Duet's by a common phase and a scalar before
normalization. A wait can differ more. Ignoring admission gives a
mixture of the unchanged hand and the floor wait operation. Duet's
single wait filter generally retains different coherences.
Consequently matching the first rates does not match later histories.

A contact still gives a normalized quantum operation. Take the
mixture over the finite [admission patterns](candidate.py), apply
the two complete local instruments at admitted homes and the
identity elsewhere, then apply the original conditional action.
All phases, measurements and ledger checks following readiness run
in the same Duet code. This introduces a correlated local coin and
changes the measurement. It adds no fitted coupling.

## 2a · What the clocks identify

Consider repeated first questions with fixed product inputs. Let
$r_i$ be home $i$'s ready probability when admitted and $p_i=a_i r_i$
its marginal. Conditional on the common draw the measurements of
the hands are independent. Thus

$$P(i,j\ \mathrm{ready})=\min(a_i,a_j)r_i r_j,\qquad
\frac{p_i p_j}{P(i,j\ \mathrm{ready})}=\max(a_i,a_j).$$

For a reference $h$ with $a_h\leq a_i$, a tick at $h$ therefore
gives $P(i\ \mathrm{ready}\mid h\ \mathrm{ready})=r_i$.
The ratio of the two measured rates at $i$ gives $a_i$. A difference
of spare holdings is $32\log(a_{\rm low}/a_{\rm high})$ with
Duet's price unit. Both the price law and the ordering of the
reference are supplied. Without the ordering, the ratio identifies
only the larger admission probability. The [wrong reference test](test_calibration.py)
makes a change invisible by putting 15 at the floor.

Home 0 uses 1 as its reference. Home 6 uses 15. Use disjoint trials
for these calibrations and for a moving ballot on 0–6, where either
split can be funded. Before looking at 6's reply predict

$$P(\mathrm{move}\mid 0\ \mathrm{ready})=p_6/\max(a_0,a_6).$$

For Duet the same calculation with independent answers returns
$a_i=1$ for each ratio, regardless of work. It then predicts $p_6$.
This conclusion concerns the first binary answers. Duet has other
detectors, including an explicit price reading.

On the [test panels](TRIALS.md) the supplied change was five spare
halves. The two references inferred $4.78\pm0.38$ on Duet Shared and
$-0.16\pm0.35$ on Duet. The errors are approximate standard errors.
A separate simultaneous count bound for Duet Shared gives **1.95
to 7.62 halves** at 95% coverage. The observed transfer frequencies
given a ready sender were 81.4% and 97.0%, against the two predictions
82.1% and 97.3%. A local classical coin explains this contrast.

## 2b · A common change in pace

Raise every incoming reserve by $b$ halves. Write $c=\exp(-b/32)$.
In Duet, on a funded offer, a tick rate scales by $c$ and the chance
of two ready answers by $c^2$. No insertion of common blank questions
alone gives both factors for $0<c<1$ and positive rates.

In Duet Shared, a draw at least $c$ makes everybody wait without
changing any hand. Otherwise dividing the draw by $c$ produces a
uniform draw for the original comparison. This proves a common
random change in pace for the **whole instrument** when the funding
decision agrees. It includes the phase of a moving hand. At fixed
marginals the joint admission probability $\min(a_i,a_j)$ is the
largest possible. Independent admission at each home would give
the same one-home operations and miss the joint prediction.

Here is the extension to free releases. Keep only the opportunities
passing the first test with probability $c$. They follow the ordinary
lottery because this test is independent of address and choice. A
uniform offset commutes with price exchanges, debits and credits.
Couple the remaining comparisons to the lower preparation until the
first ready offer whose funding differs. Every earlier displacement,
ready tick and receiver tag then agrees. Subtract the known offset
when comparing prices. This coupling proves a distributional result.
It is separate from the independent simulated releases.

In particular, measure motion through the twelfth tick at successive
holders of the sign. Any event read from the retained path, including
a reunion with home 0 before that tick, can change in probability by at
most the chance of a funding discrepancy. Count through the last tick
in both arms. One may bound this chance by counting all lower-arm
refusals for lack of funds, including empty reserve offers.
For the comparison process that keeps the lower funding rule, the
mean number of holder questions grows by $1/c$. At each question
the holder is fixed before the independent admission draw. Summing
the expected retained count to the stopping tick gives this identity.
Finite total work bounds every price, hence the holder has a positive
lower bound on its tick probability. There is no exact mean bound for
the raised process from a small refusal frequency alone.

### A phase test on the same law

Use [the 0 to 6 preparation](../duet/openwave/PHASE_LAPSE.md) with
either sign, the ground input at 0 and tag 4 on the single left there.
Set the two reserves to $3+n/2$ after the transfer. Condition on
$k$ shared stable face questions followed by the specified hold and
refund settings. Keep all answers. Let $F_j$ be the probability of
both final actions at the floor with $j$ face questions.

Home 0 remains on its upper two levels. The face is stable and
outside questions cannot change the local ledger on this preparation.
The other three face answers sum out. At 0 and 6 the common draw
admits both or neither. Both final actions require admission.
With $a$ inferred from 0's ready fraction relative to the floor,
the forecast is

$$F_k^{(n)}=a^2\sum_{j=0}^k {k\choose j}a^j(1-a)^{k-j}F_j.$$

[Direct sums](phase.py) over the three possible branches at 6
agree through six questions for $n=1,12,32$ and both signs to
within $10^{-12}$. These are conditional probabilities of the
executable instrument. No claim is made of resolving a fringe from
the sampled flights. A complex multiplier $z$ changes to $1-a+az$.
At $n=12$ the angle ratio is about .68665 while the tick ratio is
.68729. Scaling a deterministic phase by the tick ratio fails.

### What two return clocks exclude

Take an upper hand on a sign at 0, upper spectators and blank edges.
Give 6 three spare halves and every other home one. Both signs work.
A move to 6, followed by $k$ stable face questions at 6 excluding
0 and then a refund to 0, has positive probability for every
finite $k$. Choose ready answers throughout. The only occupied
edge has magnitude one so no face releases work. The refund is
funded even after both participants paid a half. All addresses
and required answers have positive chance on both laws.

Exclude the departure and include the refund. Home 0 counts **one**
tick while the sign counts **$k+1$**. [The executable check](test_shared.py)
also checks the restored ledger. No two fixed positive durations
per tick can make every such trip timelike with home 0 inertial
in a flat chart. For large $k$ the traveller already exceeds home
time before any positive range is required. This excludes that
pathwise clock rule. A noisy clock, a different frame or a duration
inferred from more than local counts needs its own calibration.

### A limit on attraction

Return to that opening. Condition on a moving ballot at the first
question of both participants. On 0–1 both readiness probabilities
are .946369. On 0–6 the second falls to .889031. Even allowing
arbitrary correlations of the answers, the first pair acts with
probability at least $2(.9463688)-1>.89273$ and the second with
probability at most .88904. The first inequality counts the union
of the two failures. The second requires the receiver to be ready.

Thus sharing the random draw cannot favour entering the higher
reserve on this comparison. The bound assumes unchanged individual
rates on the moving ballot and action exactly on joint readiness.
It concerns the first funded transfer. It does not measure a force.
A gravitational interpretation needs independent ranges, motion
and a measured source on the same region. Neither a timelike
calibration nor an electron identification follows here.
