# How much work does a travelled sign release?

22 December 2026 · 1 and 2a · Duet L0 · OW-02, OW-03, OW-30

**On nineteen actual travelled stops, two observers recover a difference
of exactly two whole work units against a transfer on the same edge.**
Neither the opening total nor a formula for edge energy enters this
difference. Splitting the two units equally between the signs requires
an additional assumption. A charge-dependent shift of the individual
energies preserves every record of this experiment.

[Primary recount](measured.json) · [Opposite placements](calibration.json)
· [Clock uncertainty](slope.json) · [Primary archive](release.json.gz)
· [Control archive](controls48.json.gz)

## Read the stop and price the same edge separately

The [6,144 primary starts](release.py) put one sign at 0,
its opposite at 1, and one spare reserve half each at 0,4,6.
All contacts are free until cancellation and the next question at
each endpoint. Start the hand at 0 in score zero and the others on
the upper ray 4. Reverse the signs in alternate trials. Supplies are
counted in half units. Six is the floor.

In the [control](controls.py) put the opposite sign at 4 instead,
with the same three spare halves now at 0,1,6. Use the same hands and
the same free lottery. The purpose is to permit an ordinary 0→1 move
while preserving the number of signs, reserve above the floor and
blank initial edge. Use seeds [202612220058,i]. The [first 24](controls.json.gz)
included four positive and zero negative 0→1 launches. Extend the
lot to 48 to see whether a negative launch gives the same price.
Keep all starts and all 5,448 offers. These draws establish the
existence of paid comparisons. The extension was chosen after looking
at the first lot. No frequency claim uses it.

Each row in the following table is a both-ready offer at the same
0–1 edge in the same direction as the signed crossing. Choose 0
for a double leaving 0 and 1 for a vacancy leaving 0. Keep the strict
stop with that same choice. In either event the gain at 0 is minus
the departing sign. In an excursion the newly received single at 0
has work and phase answers. At a strict stop the two new singles do.

| Matched record | Initial halves | Final halves | Change in whole units |
|---|---|---|---:|
| Sign at 0 moves to single at 1 | 7,7 | 6,6 | −1 |
| Two opposite signs at 0 and 1 cancel | 7,7 | 8,8 | +1 |

The 48 controls supplied seven positive and three negative such
0→1 transfers. In the primary archive 2,538 signs starting at 0
travelled before stopping. Of these, 38 stops had that exact incoming
price and **19 matched the choice too**, seven positive and twelve
negative. Examples in zero-based archive order include 592 (positive,
four round trips, 48 and 74 carried ticks through the stop) and 715
(negative, one round trip, 47 and 55). Both end with phase tag 0
at 1. [The reader](read.py) infers the sign on every excursion from
the departing home and the accepted direction and checks it against
the supplied label.

This comparison measures the **increment for a cancellation against
a signed transfer**. Reading that difference as the entire sign-pair
contribution assumes the common cost of writing an edge at the same
input and the same carriage convention. The law enforces those
assumptions. An account with an extra charge paid only for cancelling
can reassign that contribution. The records measure no conversion to
electronvolts or seconds.

### Why the calibration needs a second placement

There are three spare halves. A first moving odd comparison spends
one at each party. Only one spare half remains, too little for another
blank move. A single written edge cannot cause a face release. As the
contact graph has no triangles, leaving either endpoint of the
adjacent pair puts the two signs out of contact. They cannot cancel
until the last move is retraced. Retracing refunds both halves, including
if the third half has moved in the meantime. Inductively every excursion
returns, with the 0–1 edge blank at the stop. No moving odd comparison
on 0–1 can precede a primary stop.

The reciprocal comparison works at 0–4 too. The primary histories
contain 907 negative and 993 positive ordinary outward moves from 0
there. The controls have 48 strict stops at that edge. In either
population, all strict contacts add one half per party relative to
the incoming price at the opposite end. The summed release is
independent of carriage. A deterministic check of both strict choices
and both signs covers all ten local price pairs with three spare
halves or fewer. Only three of the ten price pairs permit an odd
move. At a floor endpoint there is no such matched control. Extending
the result to all stops uses the rule's price-independent increment
above carriage, verified in [the finite ledger check](calibration.json).
The observer comparison on the nineteen price- and choice-matched
histories does not need that extrapolation.

## Which dependence on travelling age is possible?

Define a carried tick as a ready reply by the current holder before
each action. The departure mark belongs to the sender's interval.
The new holder starts on its next question. Include the strict
stop at both holders. These are sums of identified local marks along
each path. Neither an external time nor a common elapsed duration
enters the comparison.

Consider an additive account of the stop with one contribution
Mₛ(a,k) per sign s, counted at age a and after k complete excursions.
For every measured age pair the contributions sum to two.
A bipartite graph puts one vertex at each signed age and one edge
per observed stop. Along an edge either end fixes the other. On each
connected component the positive and negative contributions must
therefore be 1+c and 1−c for a common c.

| Variables retained | Records | Vertices | Components | Records in largest |
|---|---:|---:|---:|---:|
| Sign and carried age, all | 6,144 | 265 | 14 | 6,129 |
| Sign and carried age, travelled only | 2,538 | 265 | 14 | 2,523 |
| Also number of excursions, all | 6,144 | 737 | 59 | 6,047 |
| Also number of excursions, travelled only | 2,538 | 737 | 59 | 2,441 |

There is a stronger result about all legal histories. Every pair of
positive tick counts is possible. Before a first strict comparison,
ask either home for a ready reply against a waiting neighbour other
than its partner. Repeat independently, then close at 0–1. Each
word has positive probability. The prices and loads are unchanged.
For any k≥1 first make k consecutive 0→4→0 excursions instead.
The outward step is funded, the return restores the reserves and
no question involves 1. The sign at 0 now has 2k ticks, the other
has none. Add as many unilateral ready marks as desired and close.
Either sign can start at 0. Thus each admissible signed vertex
(a,k), a≥2k+1, can be paired with the opposite (1,0).
These two reference vertices also meet. There is precisely one
free offset on the complete support. This statement assumes that
M depends just on sign, age and excursion count. It does not rule
out a path-dependent allocation outside this class. Keeping the
[complete motion and clock list](MOTION.md) still gives a constant
share for each sign at a fixed opening. That comparison allows
arbitrary functions of the successive addresses, ticks and waits.

The offset cannot be removed by more such transitions. As in
[ADDITIVE_WORK](../ADDITIVE_WORK.md),
adding c times total signed excess to a work account leaves every
native difference unchanged. Reversing the preparation still gives
the same two units. Under equal sign costs this fixes one per sign.
Without that assumption the measured value is the mean. The native
ledger already chooses the symmetric assignment.

## Calibrate the upper response on a different detector

On the primary histories use the upper-block answers in
[carrier.py](carrier.py). [An independent recount](sharp_check.py)
matches every count. Before asking, a hand initially in the upper
doublet stays there under filters and quiet turns. A transported
upper sign stays there. A new single is retained for later counts
only when the native sharp reading is 4. At the stop use the incoming
hands and take no later answer. Eligibility and price are decided
before observing each selected answer. Joint readiness is unnecessary.

| Incoming halves | Ready | Wait | Ready probability estimate |
|---|---:|---:|---:|
| 6 | 1,896,707 | 45,973 | .97633527 |
| 7 | 135,842 | 7,749 | .94603422 |

For a fixed price let y,w count ready and wait. At each hypothesized
conditional ready probability p, mix the likelihood ratio for any
fixed binary alternative against the beta(½,½) density. The result is

    B(y+½,w+½) / [π pʸ (1−p)ʷ].

The next ratio has conditional mean one for a selected answer under
the hypothesis, with no change for a skipped answer. Multiple replies
to one proposal can be read in home order before its joint action.
The argument allows adaptive numbers of questions and stopping.
The probability of ever reaching 200 is at most 1/200 for each true
p, so both true price rates are retained simultaneously with at
least 99% coverage. [The implementation](mixture.py) inverts each
ratio numerically and propagates the endpoints through twice the
logarithm of the ratio of rates. A separate log-gamma evaluation
checks the numerical endpoints.

**The price slope is .06305459 per whole work unit**, with a joint
99% interval [.05599,.07032]. The native law equates this slope
times a score gap with the magnitude of a relative phase rate per
ready mark. Taking one unit as the gap predicts the phase response
tested on the transported hand. That conversion is supplied.
The price slope and pair comparison alone cannot establish the
beat. The upper hand has only one score and incurs the identical
contact bill.

## Do the two signs beat at different rates?

As a post hoc check, separate the runs by the sign launched at 0.
Use exactly the [same filters](METHOD.md#likelihood-of-one-history)
and recorded turns. Let $p,m$ be the constant phase steps per ready
answer for double and vacancy in the principal interval. If each
tracks its share $1\pm c$ with the same positive conversion, then
$c=(p-m)/(p+m)$. This hypothesis is extra. The measured pair bill
alone places no such requirement on the phase.

| [Record](offset.json) | Best sampled $p$ | Best sampled $m$ | $c$ with unknown scale | $c$ at scale 1/16 |
|---|---:|---:|---:|---:|
| Free, 3,072 starts per sign | 0.05808 | 0.06486 | [−0.211, 0.095] | [−0.171, 0.058] |
| Guided, 1,024 starts per sign | 0.06229 | 0.06259 | [−0.038, 0.033] | [−0.028, 0.023] |

The [reader](offset.py) inverts the likelihood separately for each
sign. Both numerical 99% sets lie above zero. Their rectangle has
at least 98% nominal coverage within one panel by the union bound.
The opposite corners give the unknown-scale bounds. At fixed scale
$b=1/16$, substitute $m=2b-p$ and invert the joint likelihood
against the fixed equal split for a nominal 99% set. For each vacancy
amplitude replace its coefficient $a_k$ by
$\overline{a_k\exp(-2ikb)}$. Its squared modulus at $p$ now gives
the vacancy likelihood at $2b-p$. Bounds are rounded outward. The
coverage statements concern these specified comparisons in isolation,
without adjustment for exploratory choices.

The guided panel distinguishes a 5% offset in the phase rates under
both assumptions. The free records leave offsets of this size
possible. A reassignment of energy that leaves the two steps alone
has exactly the original likelihood for **every** offset. An independent
energy comparison must break this ambiguity.

## What remains to distinguish

The [rest-energy premise](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
and [internal clock packet](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
require an independently identified mass, a frame and the phase law.
The [mass shell](../../../../../Lean/Geometry/MassShellKinematics.lean#L52)
also needs a momentum standard. This experiment gives a recoverable
pair bill and a score-phase check in local units. A transported local
oscillator and the signed energy offset remain viable.

The next discriminator is an impulse or recoil test on the selected
surviving sign at two independently measured momenta with the edge
and reserve accounts matched. Infer the energy scale from that test
before opening the phase data. Compare the extrapolated rest value
to the carried frequency and hold out a third momentum and wavelength.
Counting hops per tick in this archive cannot supply that calibration.
Neither the individual physical rest mass, a rigid freely observable
rest beat nor a massive matter-wave dispersion follows here.

## Reproduce

Use the repository environment from its root.

~~~sh
python -m model.candidate_laws.duet.openwave.free_age.controls
python -m model.candidate_laws.duet.openwave.free_age.read
python -m model.candidate_laws.duet.openwave.free_age.sharp_check
python -m model.candidate_laws.duet.openwave.free_age.offset
python -c "from model.candidate_laws.duet.openwave import free_age as f; f.verify()"
~~~
