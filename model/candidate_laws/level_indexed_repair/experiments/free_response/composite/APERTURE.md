# Opposite signs at one receiver

**32676953 can collect two payable jobs with either +1 or −1 on
the same meter.** In both cases every signed change fits within two
working contacts of the receiver. The grants come from three contacts
away. The opening, detector and receiving priority stay fixed. Only
the placement of the two grants changes.

The result holds for the [specified apparatus](aperture.py) on
level-indexed repair v0.1. The final law remains open. This is the
[conserved count modulo three](../../particle_identification/charge/README.md).
The two launches have different histories and different numbers of
donors. Neither the electrical interpretation nor a particle species
follows from the reading.

## 1 · What changed in the search

The [one-contact limit](RANGE.md) applies when both grants start
at the same register. Here we allowed the detector another contact
and the donors to separate. We used the count constraints and a
search over first doors to design the opening at 32676953. We
[specified the comparisons](APERTURE_PLAN.md) before acquiring the
books. The selected guide has 27 single residents, no marks and an
empty exterior. Each comparison starts from the same settled opening
with no later grants. We count contacts without assigning lengths.

Let D be the receiver. Its neighbours are P = 32676930, Q = 32676940
and T = 32676958. V = 32674355 is one contact beyond Q. At the first
comparison where D can pay twice, the change from the common cold
reference is zero everywhere except the entries shown here.

| Two grants | Payments in the history of the catch | D | P | Q | T | V | Total modulo three |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32676936 and 32676938 | 18 | +1 | −1 | −1 | −1 | 0 | +1 |
| Both at 32674364 | 14 | 0 | −1 | −1 | 0 | +1 | −1 |

On the second row, ignoring V would give +1. A single station's
price and even the sum out to one contact miss the distinction.

## 2a · What the receiver can predict

D hears T, pays P, then hears P and Q on the split launch. On the
double launch D hears P and Q before paying. Their relative order
can reverse with receiving priority. In either case the next three
jobs at D cost **0, 0, 1** further grants on disposable copies.
Those prices alone cannot distinguish the launches.

D pays Q and T next on the split launch, P and Q on the double.
The difference has a simple control. D opens at P and cycles through
Q and T. Two grants placed directly at D pay P and Q. Three pay
P, Q and T. The last two exits therefore reproduce both results.
The split launch used one earlier issue. Every next door follows
from the number of earlier issues. These observations cannot establish
a response to an independently reversed electric field.

## 2b · Who else can identify the release?

Try all 190 unordered pairs on the 19 residents outside the detector.
Ten launches let D pay twice together. On each of the three mountings
below, only the two forecast launches also gather every signed change
within two contacts. D identifies each of them by the short sequence
above. This inference uses the tested set of possible launches and
the calibrated opening.

Q's first payer alone can give a false match. A receipt from 32676943
followed immediately in Q's book by its own payment to D identifies
the split launch. A second witness, 32676955, can independently pick
it out by hearing 32676938 and 32676948 before its first issue.
We found these extra comparisons by inspecting the recorded trials.

For the double launch, even comparing the **complete
books of all nine other registers** within two contacts leaves two
alternatives in the unmarked payment words. A grant at 32674364 paired with one at either 32674360
or 32674367 gives exactly those books. Each alternative has total
sign +1. D pays between the receipts on both alternatives. That one
distinction is missing from the nine other records.

The second alternative gives an even stronger control. Outside D and
the two possible donors, the only changed book belongs to 32674362.
It is empty on the double launch and records activity on the alternative.
Without a deadline, waiting for that activity to be absent cannot
positively identify the double launch. This statement concerns the
unmarked payment journals without an additional inquiry.

| D | Split donors | Double donor |
| ---: | --- | ---: |
| 32676953 | 32676936 and 32676938 | 32674364 |
| 32670721 | 32674310 and 33360896 | 32676866 |
| 32674381 | 32674420 and 32674394 | 33360944 |

We translated the same 27 roles by preserving the cyclic order of
contacts at the six receivers in the [range test](RANGE.md). Twelve
mountings preserve the internal contacts and the two-contact separation
from the donors. On the other nine mountings the source signs reverse.
The same two jobs reach D on each launch. Yet three mountings keep
all changes inside for the split launch alone, three for the double
launch alone and three for neither. The same receipt pattern does
not certify localization on an uncalibrated mounting.

The [reader](together.py) replays every local word through clearance.
For each double catch it matches both ends of each payment, follows
the local predecessors back from D's receipts and checks where both
jobs and each signed change are accounted for. The two forecast
launches also have price measurements at each active cut, including
the next door on copies. The count from the tickets agrees with the
measurement. The history sizes count payments, with no conversion
to proper time. A [counting argument](RESIDUE.md) shows that the
two jobs cannot carry every signed change away from the receiver.

In the [same-port experiment](../../particle_identification/photon/static_response/mass_support/charged_probe/packet/same_port/README.md)
one earlier payment at an upstream door changed the answer to an
inquiry about a single job. Here the last inbound pair is common, while the history
before it differs. A whole sign at one point and a collective reading
in the surrounding region are separate tests.

The [credit comparison](CREDITS.md) removes this ambiguity without
a grant. Designate P and V as the readers. The reports already
carried on ordinary payments then expose a joint arrival at D.

## 2a and 2b · One paid question replaces the wait

The [next prediction](QUESTION_PLAN.md) uses the problem at 32674362.
Call it W. First V hears 32674364 and Q hears V, each on its first
receipt. These two positive reports select exactly the three tied
launches out of 190. Now give W one grant. Read the next payment by W.

| When the controller gives W the grant | Both grants at 32674364 | The two alternatives |
| --- | --- | --- |
| Before service | 32674367 | 32674367 |
| After the two reports | 32674367 | 32674347 |
| After clearance | 32674367 | 32674347 |

On the double launch W still faces its first payee. On the other
two launches W has already paid that neighbour and turns to the next.
The early control shows why the positive reports matter. Across the
12 mountings and both priorities the question after the two reports
identified the double launch in all 24 cases and rejected all 48
alternatives. D's entire unmarked journal was unchanged in all 216
comparisons, including the early and late controls.

This second identification uses no report from D or the possible
donors. It needs a supplied controller that sees the two reports
and funds W. The question changes the apparatus and has its own
signed price. The localized readings in the table above belong to
the original unprobed runs. No assumption about how long to wait
for an absent receipt enters the triggered decision.

Run `python -IBS reply.py` to [check](reply.py) the
[question books](inquiry.json.gz) or `python -IB inquire.py` to
[repeat the intervention](inquire.py) at both collar widths.

## Reproduce the original comparison

Run `python -IBS together.py` on the [books](aperture.json.gz).
Run `python -IB capture.py` to [reacquire](capture.py) both priorities
on Level 202 collars of widths four and seven. The two widths give
identical archives. The 12 mountings and two priorities give 4,560
launch comparisons per width, plus price measurements and local controls.
