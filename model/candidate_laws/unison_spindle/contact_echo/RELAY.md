# Can a home see the reply before any of its transfers change?

**Yes, on a specified set of Unison Spindle records.** An earlier
choice at home A can enable a reply at B. On 165 enabled cases
the loop meters at A identify the reply 112 times before the first
local transaction word that could distinguish it. The electric
meters give 92 correct votes. Only the loop votes clear their
threshold. Both instruments resolve a pooled response when they
also use its predicted magnitude.

The test uses other comparisons made later to select the cases
and predict the waveform. A [separate forecast](#choosing-the-question-before-the-reply)
with the next report hidden resolves an average return on both
readers. The surface law already predicts these observations.

**Can the receivers identify one reply?** On [three successive
contacts](#can-a-single-input-identify-a-reply), one local input
and a threshold from earlier records identify 47 of 210 enabled
replies. One extra comparison raises the count to 92 and reveals
why the reply can look like a copy.

[Design and bounds](RELAY_PLAN.md) · [Results](relay.json)
· [Forward forecast](prefix.json) · [Finite algebra](Relay.lean)
· [Reader tests](test_relay.py)

## 1 · What is a reply?

On 768 fresh Level 2 settlements per law, homes 0 and 319
compare their delivered histories. Spindle and Loom give one
shared transaction and field record per preparation. Their
hands differ. A reply is a local allocation enabled by the
earlier comparison. The relay has no instruction to send a
message.

Changing a decision at A can change a later load at B by
one unit. That changes the parity of the total at B's first
appointment in its next report. With an even total the winner
makes no difference to the allocation. With an odd total one
winner can cause a unit change back at A. The [four lists](relay.py)
must give the following differences from the disabled case,
where the same sign applies throughout a start.

| Launch enables B | Relay choice | At B on reception | At A on return |
|---|---|---:|---:|
| No | Either | 0 | 0 |
| Yes | 0 | ±1 | 0 |
| Yes | 1 | ±1 | ±1 |

Keep the **same question under all four assignments**. The first
choice of question changes on 394 starts. Another 25 fail the
termination or reunion check and 24 have no candidate. On the
remaining 325, just one assignment is measured. The other three
are calculations from the same settings. The two homes lie
3 to 11 contact steps apart, with median 4.

A's closing load can stay unchanged even when a neighbour's
input in one of A's words differs. The early test stops before
either change. It uses 1 to 28 local reports, with median 11.
The comparison favours long such intervals by design. These
counts give no estimate of typical travel duration.

## 2a · What the receivers can read

### Choosing the question before the reply

Use all 768 starts again. Before the next allocations, find a
previous comparison at A that could switch the next pair at B
between odd and even. Use the recorded appointment order to
predict how much the sign at B should contribute to A's next
closing load. Use the sign only in scoring. The alternative
earlier decision need only permit the next report. The later
histories may settle differently.

| Next total | Questions | Distinct pair decisions | Predicted strength | Closing load | Electric reading |
|---|---:|---:|---:|---:|---:|
| Odd | 200,499 | 86,567 | 1 | [0.461, 1.566] | [0.152, 1.557] |
| Even | 272,047 | 160,712 | 0 | [−0.505, 0.523] | [−0.615, 0.655] |

Both odd intervals exclude zero. Both even intervals include
zero. These are averages weighted by predicted response.
Questions sharing a sign or contact can depend on one another.
The [bound](RELAY_PLAN.md#a-forecast-chosen-before-the-reply)
accounts for those dependencies. A [second calculation](prefix_check.py)
replays every proposed change through its last required close
on the Loom copies. Running that check beyond the last use
encountered different stopping times for the two choices.
Restricting the replay to the stated forecast horizon checks
all 472,546 comparisons. They pass. This was
a supplementary test specified during replay verification
before scoring. The verification log exposed run lengths.

### Can a single input identify a reply?

**Yes, sometimes.** On L2-4202093 home 133 compares first
with 298 in report 18, counting from zero. The next comparison
of 298 is the first of 301. At its next contact 301 brings
two units to 293. The three earlier loads at 133, 298 and
301 were 1, 2 and 1. Had 298 received only one unit it could
have passed at most one to 301. Thus 293's incoming two
identifies the choice at 133.

Reversing that first choice in the calculation changes the
closing loads at 293 and 138 from (2,1) to (1,1). This would
disable the first decision of 293 in report 19. In the actual
record, 293 compares with 138 and 138 with 141. Home 141
brings two to 133. The earlier loads were 2, 1 and 1.
The same reasoning identifies the reply. Receivers 0 and
319 can check both inferences after delivery. A live station
would need access to the three earlier loads or their threshold.

**Exact rule.** Separate the source and receiver by three
contacts. The source and its peer compare first with each
other. On an odd total \(2k+1\) the peer receives \(k+x\),
with \(x\) zero or one. The peer next meets a third home at
that home's first appointment. It brings its earlier load
\(d\). Write \(y=1\) if the opening sign favours the third
home, zero otherwise. On its second contact this home
brings the receiver the input
\[
 V=\lfloor(k+d+x+y)/2\rfloor .
\]
Compare with \(r=\lfloor(k+d+1)/2\rfloor\) from the earlier
report. Below \(r\) the source won. Above it the peer won.
At equality both are possible. Exactly one of the four equally
likely assignments is decisive under independent fair signs.
The [finite proof](Relay.lean) and [reader](individual.py)
also cover a useful control.

**Disclose one more opening sign.** Given \(y\), decide before
reading \(V\) whether \(k+d+y\) is odd. If so,
\(V-\lfloor(k+d+y)/2\rfloor=x\) for either source decision.
If even, the input cannot distinguish them. This reader uses
a setting at the middle comparison. It still hides the remote
decision.

**What actually occurred?** This [later analysis](individual.json)
uses the same 768 settlements again. The first 96 informed the
design. Count all 540 directed routes with a reverse route of
this form. Use launches at reports 1 through 48 while available.
For each decisive launch check the two possible outcomes of
that first comparison with all other signs in its report fixed.
The check uses the full launch report. On the reverse route
use the very next report. Keep its remote decision hidden
until scoring, even if the run ends there.
The counts can overlap. They describe the records and carry no
independent validation claim.

* Of 22,632 opportunities, 2,647 have an odd total. The first
  input decides 662. Four stop there, 400 have an even next
  total and 48 keep an odd total under reversal.
* On the remaining 210, reversing the launch disables the reply
  in both service orders. The threshold alone resolves 47 replies
  on 40 histories. It leaves 163 undecided. With the extra opening
  sign the reader resolves 92, including all 47. The remaining
  118 inputs carry no distinction given that sign. Every decision
  agrees with the withheld comparison. An independent count
  from the peers' words on the Loom copies reproduces both totals.

**Does the relay copy the first choice?** The two winners have
the same role on 46 of 47 decisive pairs. Selection explains
why this can happen. When \(k+d\) is even only the peer can win
decisively. Otherwise only the source can. On 202 of the 210
prefixes this one possible decisive role already matches the
outward winner. With the extra opening sign both roles are
readable. The source wins 52 times and the peer 40 times.
Just 46 of 92 match the first choice. The launch can enable a
fresh decision without copying its value.

### Distinguishing the relay choice at A

For the selected 325 cases use A's own three corners and three
contacts. Give the [decoder](relay_signals.py) the comparison
settings apart from the two choices and compute all alternatives.
For the binary votes disclose whether B is enabled. The full
window includes up to 24 reports counting from the returned load.

| Reading | Before the first changed word | Full window |
|---|---:|---:|
| Loop votes on enabled cases | 112/165 | 162/165 |
| Electric votes on enabled cases | 92/165 | 153/165 |
| Loop votes on disabled cases | 81/160 | 82/160 |
| Electric votes on disabled cases | 76/160 | 76/160 |
| Loop gain on enabled cases | [0.795, 1.303] | [0.941, 1.077] |
| Electric gain on enabled cases | [0.493, 1.473] | [0.832, 1.080] |

Six enabled and ten disabled cases tie on each instrument
in the shorter window. Keep ties in the denominators. Before
release the two controls give 171 and 173 positive votes out
of 325. All four disabled gain intervals include zero.
[An independent decoder](relay_check.py) rebuilt the four
lists from the other service order, used the upper contact
endpoint and compared squared distances on raw readings.
It reproduces every vote count in the two windows and the
following challenge.

**Hide transfers after release.** Among 160 enabled cases with
twelve reports, the loop reader gives 95 correct and the
electric reader 91. Each gives 62 of 157 on the disabled
branch. Eight histories are short. None clears the 0.0005
threshold. This challenge still selects the relay using the
later history. The forward forecast above answers a different
question about the next allocation.

### Can two separate effects explain the reply?

Allow the two choices to have arbitrary additive effects on
the mean waveform, different on every start. Under common
additive detector noise, the four signed interaction scores
sum to zero. At most three can be positive. A second test
uses their magnitudes with a cap. It bounds how many starts
must violate this explanation without naming them.

| Instrument and window | Positive votes of 325 | Capped log evidence | Minimum exceptions |
|---|---:|---:|---:|
| Loop before local change | 198 | 16.90 | 33 |
| Electric before local change | 169 | 8.85 | 5 |
| Loop full | 302 | 75.63 | 239 |
| Electric full | 280 | 50.51 | 154 |

Only the full windows pass the three-in-four vote test.
All four capped tests exceed log(2000). The short-window
results need the magnitude information to exclude additivity.
The same starts enter both tests.

### Can a delay explain the measurements?

Keep the midpoint of the two active predictions. Shift their
difference later by one to four local reports. Allow independent
constant offsets per channel and a free amplitude per start.
The loop readings reject every tested delay on both windows.
The electric readings permit one report of delay on the short
window. They reject the other tested delays there and all four
on the full window.

**A comparison without predicted waveforms.** Subtract the
recorded transfers from the electric change. Compare the
remainder to the force read on the three local corners.
The [time-order test](relay_force.py) allows a different constant
gain on each start and in each of two directions. It uses the
order of changes in the two instruments. For the gain intervals
alone use one common multiplier per group in [0,2].

| Interval | Same-report gain | Gain using previous loops | Previous loops, time-order p bound |
|---|---:|---:|---:|
| A, departure to return | [0.817, 1.272] | [0.727, 1.251] | 0.000019 |
| A, before local change | [0.639, 1.136] | [0.543, 1.095] | 0.000310 |
| B, one opening | [0.066, 2] | [0, 2] | No ordering test |

Gain alone leaves both alignments possible. The time-order
comparison rejects a one-report delay at A in both windows.
The same-report comparisons have bounds of 0.84 and 0.57.
The test measures the timing of the local force. It uses
all selected starts and does not isolate a remote contribution.

### What the hands add

Use the [earlier calibration](README.md) on signs touching
the marked intervals. On Spindle 930 signs at A bound the
rate multiplier to [0.939, 1.037]. At B 292 signs give
[0.520, 1.532]. Moving the marked turns to the last opening
before analysis loses 47.31 log units at A and 1.81 at B.
Only A clears log(1250). The corresponding Loom intervals
are [0.915, 1.080] and [0, 1.702]. Deferral preserves its
native sign probabilities.

Among 325 trips the joint test needs at least three exceptions
to stopping one Spindle hand. Using only enclosed signs leaves
stopping possible. The test permitting deferral at either end
also survives. The two instruments have different uncertainties.
A link from impulse gain and hand angle to a common physical
duration remains open.

## 2b · What follows for geometry?

A change in the local transfer list can come too late to mark
the first detectable response. The two receivers can check
this on the same histories. They can also distinguish the
order of the local force and the contact response. The tested
surface dynamics already allow both effects. The conditional
decoder uses other homes' settings after settlement. It does
not give a live observer a clocked emission and reception of
light. A range still needs a calibrated signal speed and delay.
Depth, expansion, gravity and particle identification remain open.

The three-contact routes expose the missing timing measurement
directly. Suppose the two stations have one common period P
between successive first contacts. Denote the offsets of the
two receiving slots from their own first contacts by u at A
and v at B. A measures P + u and B waits P − v. Subtracting
leaves u + v for the two legs. The period cancels, even when
known exactly. The transaction words order those contacts
without determining the two offsets.

**What if the launch and return use the same slot?** In a
[controlled experiment at 7 and 78](CROSSED.md), both trips
do. The later launch changes a transaction at 78 first and
returns first. All 16 combinations of the two launches and
two replies preserve the correspondence.

## Replay

The [booking](RELAY_PLAN.md) at `57d4cea24` precedes generation.
The four-way tests at `4a294def1` and the separate local force
test at `a363bb5dd` precede inspection of the outcomes.
The supplementary forecast at `58ef40619` precedes scoring.
The combined error allowance is 0.0484 under the stated
detector and sampling assumptions. Each interval in the tables
is rounded outwards. Numerical checks use double precision.

Use the [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the linked commit. All three result files bind the eight manifest
SHA-256 digests for L2 seeds 4194093 through 4961093 by 1,000.
All 1,536 runs settled and replayed byte for byte. Set LDC
to the clean checkout. Use a fresh output directory.

~~~sh
p=model.candidate_laws.unison_spindle.contact_echo
python -B -m "$p.panel" temp/relays "$LDC" --workers 4 --relay
python -B -m "$p.relay_study" temp/relays --markers temp/relays/events.json --out temp/relays/summary.json --workers 4
python -B -m "$p.relay_check" temp/relays temp/relays/events.json temp/relays/summary.json --workers 4
python -B -m "$p.return_prefix" temp/relays --out temp/relays/forward.json --workers 4
python -B -m "$p.prefix_check" temp/relays temp/relays/forward.json --workers 4
python -B -m "$p.individual" temp/relays --cases temp/relays/cases.json --out temp/relays/individual.json --workers 4
lean model/candidate_laws/unison_spindle/contact_echo/Relay.lean
~~~
