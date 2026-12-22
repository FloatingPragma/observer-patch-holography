# Can coordinated repairs change the clock comparison?

**1 · The earliest possible stop is known after every recorded
prefix.** On all four 320-home Unison Loom spheres the first
decision must be to continue, even if every comparison winner
can change. From the opening, two writes suffice to stop each
sphere with different choices. We have a matching lower bound
and a legal sequence for each of the 362 prefixes before a stop.
From 76 prefixes one more write suffices, from 166 it takes
two, from 110 it takes three and from ten it takes four.
In 356 cases a legal sequence stops earlier than the archive.

**2a · Clock evidence.** Across 623 first readings the largest
absolute hand phase exceeds **0.414 radians** at the stated
confidence level. This comparison needs the opening analyser
and no spacetime geometry. The 426 first readings that also
qualify for the duration test give a lower bound of 0.392
radians. Direct matching permits at most 0.3083 under the
order and preparation assumptions below. With only later
readings of hands that stayed in place the test is inconclusive.

**2b · Physical interpretation.** The result depends on what
the consent relays communicate. Treating every scheduled relay
as a causal channel removes the comparison. The [flat and
expanding examples](CONSENT_ORDER.md) both survive in that
case. The observations leave proper time, the geometry and
particle masses open. Loom is a candidate. The final law has
not been found.

[Timing results](consent_clock.json) · [Reader](consent_clock.py)
· [Stopping certificates](consent_paths.json) · [Integer checks](consent_paths.py)
· [Lean argument](JointConsent.lean) · [Tests](test_consent_clock.py)

## What is allowed to change?

Use the [four level 2 deliveries](manifest.json), L2-6093,
7093, 8093 and 9093. Receivers 0 and 319 compare both ends
of every appointment after settlement. For each completed
label i, including the opening at zero, fix the actual
reports through i. Preserve all appointments. From the next
write allow **any joint choice of winners** on the entire
sphere. The opening contrast on each seam cancels the common
electric reading and has full sign support. The alternatives
are calculations from the reports. The recorded history
itself remains unchanged.

Let F(i) be the earliest label at which consent can report
a stop. Prior to F(i) the delivered decision is forced to be
3, meaning continue. At F(i) grant universal reach, even if
the actual history ends there. This is generous to the
possibility of a signal. It concerns a fresh choice after i.
It gives no timing to the intermediate messages that compute
consent. The [single choice test](CONSENT_ORDER.md) changes
one winner and uses a common set of broadcast labels instead.

## How to verify a deadline

Each appointment splits the sum of its two loads as evenly
as possible. An odd sum permits either orientation. Count
a vacancy and a double as opposite discrepancies. Across
one contact each may move, stay or cancel with its opposite.
No contact creates a discrepancy. After a stop, further
applications of this rule would preserve the absence of the
scarcer kind. Thus it suffices to exclude a stop one write
before the proposed deadline.

1. Propagate possible locations through the appointments.
   At a contact both output sites inherit both sets of
   possible origins. Each initial discrepancy of the
   scarcer kind needs a distinct opposite whose possible
   locations overlap its own by the deadline. The
   [matching test](joint_consent.py) rules out the preceding
   write in 355 cases. A second implementation finds a set
   with too few neighbours in each case.
2. In seven cases the individual paths compete for contacts.
   Score each wire by an integer. A selected discrepancy
   of the scarcer kind scores one, a selected opposite
   scores minus one and everything else scores zero. The
   selections may differ on the same wire for the two kinds.
   For each contact enumerate the 13 legal ordered input
   and output pairs. Charge the largest possible drop in
   score. Only two wires change. When the initial score
   exceeds the sum of all charges the scarcer kind must
   survive. In L2-8093 the first write starts with score
   nine and can lose at most eight.
3. At the proposed deadline a [replay](consent_paths.py)
   reaches a stop exactly. Both legal service orders give
   the same deadlines. No search program is trusted for
   this check.

The [Lean proof](JointConsent.lean) gives the local inequality
for the matching obstruction and sums the charges for general
markings. For a deficient set, mark its possible descendants
forward in red and all ancestors of those terminal sites
backward in blue. At a red input both outputs are red and
blue. Otherwise the negative part cannot grow. Thus the
cost is zero. At the start the score is the size of the
deficient set minus the number of possible partners. The
Python checks construct the finite graphs and verify the
seven other cuts using integer arithmetic.

### Certificate format

In each settlement the i-th entry of `changes` counts from
zero. It gives the lag F(i)−i and a list of reversed
opening comparisons. Address a seam e in the r-th subsequent
write by 480(r−1)+e. Even sums leave the winner unused.
For each exceptional i the two hexadecimal masks in
`cuts` mark positive and negative scores. The low 320
bits index the starting homes. The next two bits per
address index its outputs in increasing home order.

The witnesses were found by Boolean satisfiability search
with Glucose4. Each wire has two mutually exclusive bits
for vacancy and double. At each contact allow exactly the
local triples of input sum and two balanced outputs.
Require the scarcer kind absent at the end. For the seven
cuts use a linear program with scores in [0,1] and [−1,0],
one loss variable per gate and an opening excess of at
least one. Minimize the sum of absolute weights and losses.
The supplied binary markings pass exact enumeration. Neither
a solver nor its numerical tolerance enters replay.

## Which records can time a path?

Use the [moving hand comparison](MOVING_HAND.md) with its
wider order and two extra versions of reach. A hand at B
resets at i and triggers at j. Require a later path to
home 0 by the actual stop. Find an event at 0 with label
k incomparable to both endpoints. In addition to the
ordinary contact and loop checks require

\[
                 k<F(i), \qquad j<F(k).
\]

These tests bar a change of decision from B at i reaching
0 at k and from 0 at k reaching B at j. They fix the
recorded prefix separately for the two directions.
F cannot decrease because fixing more of the recorded
history removes alternatives. Indirect paths through
a later release cannot advance this bound. A path in
the reverse direction would also give one of the two
forbidden paths by transitivity along B.

* **One prefix** requires the stronger condition
  \(\max(j,k)<F(\min(i,k))\). Every intervening decision
  is forced even with a common earlier start.
* **Local choices** allow arbitrary changes only inside
  the forward contact and loop reach of the sender, widened
  by two versions. Before the first changed decision, a
  recorded minority load outside that reach remains untouched.
  Conservation forces the opposite kind to survive too.
  Grant universal reach as soon as this argument fails.
* **All relays** grant universal reach at the next label,
  whatever the flag value. No interval passes.

In the first-reading comparison use the [opening commitment](../../archived_laws/unison/versions.py)
of B at i=0 and j=k=1. The ordinary return distance from
B to 0 must exceed three labels and fit by the stop.
The hand is [prepared](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py) at the
opening by assumption. Only the opening rotations and
initial carry enter the sign probability. A shared physical
start of different clocks is unnecessary.

## A sign test that allows either sense of rotation

Assume the missing comparisons imply physical spacelike
separation. Under the [expanding chart bound](MOVING_HAND.md)
each such duration is below \(R\operatorname{arcosh}3\) in
light travel units. Direct identification of the two
modular clocks then limits the absolute phase to
\(\log(3)\operatorname{arcosh}(3)/(2\pi)\), about 0.3082
radians. This uses the moving-clock extension of the
conversion and the calibrated analyser. It requires no
constant hand speed.

Condition on the comparisons and trigger settings. The
[sign analyser](CLOCK_FIT.md) gives a plus probability
\(A+\Re(B e^{-i\phi})\). Take its range on the allowed arc,
widened by \(10^{-6}\) on each side for numerical sensitivity.
The reference plus forecast q uses the separate level 1
calibration. Project q to the nearest point p in the allowed
range **before seeing this sign**. Give a plus the factor
\(q/p\) and a minus the factor \((1-q)/(1-p)\).
At any permitted probability u, the expected factor is

\[
              1+\frac{(u-p)(q-p)}{p(1-p)}\le1 .
\]

An allowed forecast contributes one for either outcome.
This avoids losing evidence on uninformative signs. The
earlier score maximizes the probability of each observed
sign separately. Both are given in the results. Fresh
conditional sign draws let us multiply the factors.
For a fixed comparison with log product L the tail bound
is \(\min(1,e^{-L})\). The calculation subtracts another
\(10^{-7}\) from L. These are floating point statistics on
previously studied histories, with no adjustment for the
wider search over readers.

| Allowed changes and sample | Signs | Plus | L | Earlier score |
|---|---:|---:|---:|---:|
| Joint, all qualifying reset spans | 2348 | 653 | 31.74 | −119.07 |
| Joint, at least two writes | 435 | 101 | 28.54 | 10.01 |
| Joint, hands that stayed | 80 | 30 | −0.54 | −6.94 |
| One prefix, all | 1983 | 568 | 5.67 | −129.13 |
| One prefix, at least two writes | 70 | 16 | 2.47 | −0.05 |
| Local choices, all | 3027 | 813 | 95.35 | −89.34 |
| Opening, separate preparation test | 426 | 136 | 6.17 | −18.62 |

The reset spans start at label one or later and end
through 52 or the stop. With a further 0.01 allowance in
each sign probability the joint score is 26.61 and the
opening score is 4.31. On the first signs, replacing the
reference forecast by the declared turn of \(\pi/6\)
gives 6.15. Allowing any phase makes every factor one.

For a fixed set of at most k exceptions remove those
factors. The same bound holds on the remainder. Subtracting
the k largest positive log factors after seeing the signs
gives a lower score than or equal to any such remainder.
At the 5% threshold this requires at least 33 exceptions
among the 2348 joint spans under the calibrated sign model.
It does not identify which spans or why the bound fails.

## What did the hands measure independently of geometry?

Use the first write alone. Give each hand a separate angle
in \([-\pi,\pi]\) after removing whole turns. Test whether
all the absolute angles are at most c, starting at zero
and increasing c by 0.001 radians up to \(\pi\). For each c
use the projected forecast above on that arc. Stop on the
first test with \(L<\log 20\). The previous point gives a
one-sided 95% lower bound. If it overstates the maximum,
the procedure must have rejected the first true grid
hypothesis. That one fixed test has error at most 5%.
This argument needs no monotonicity of the observed scores.

| First readings | Plus | Rejected through | First retained |
|---|---:|---:|---:|
| All 623 | 195 | 0.414 | 0.415 |
| 426 with a duration comparison | 136 | 0.392 | 0.393 |
| Same 426 with 0.01 probability allowance | 136 | 0.348 | 0.349 |

These are separate bounds, with the same retrospective
qualification as the scores. Each measurement uses the
opening link, the two block rotations and the prepared reset.
No evolved link or steady rate enters the allowed family.
The first retained point is neither an upper bound nor
a measurement of a common frequency. If the proposed time
conversion is multiplied by a common positive f, the exact
expanding chart would require \(f<0.787\) from the 426 signs
under the causal assumptions. Extra windings only increase
the required duration. A separate frequency standard is
needed to read a duration from an angle.

## Reproduce

From the repository root run

~~~sh
p=model.candidate_laws.unison_loom
python -B -m "$p.consent_clock"
python -B -m pytest -q model/candidate_laws/unison_loom/test_consent_clock.py
~~~

The [manifest](manifest.json) has SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`
with LF line endings. Each witness digest covers, in sign
order, B, i, j, the sign receiver and the first qualifying
k for the joint, single and local tests, or zero when absent.
Use signed little-endian 32-bit integers. All proposed
geometry concerns these four simulations. To distinguish
the two readings of consent the [paired clock test](PAIR_DURATION.md)
checks which intermediate messages can change at a fixed
final decision. Physical access to prompt signals remains open.
