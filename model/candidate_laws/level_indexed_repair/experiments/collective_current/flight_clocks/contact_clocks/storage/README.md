# Timing stored work on a free return

**Trap 7 held one unit from 18 and then paid observer 16 in all 72
preparations.** The opening supplies the stocks and ready doors.
Ordinary level-indexed repair v0.1 runs to settlement. No controller
sends the closing payment. In the matched vacancy control the same
return reaches 7 and 16 receives nothing. The
[earlier experiment](../../../../particle_identification/energy/storage_clock/README.md)
uses independently funded reference ticks and a controlled release.
Here the clock payments take part in the release itself.
The [separate reference experiment](balance/README.md) measures
five return counts from the first packets received by two listeners.
It also tests how a failed launch can give the longest apparent wait.

## 1 · What pays for the task

Source 18 opens with five units. Its first three issues fill 7, 35
and 9. Its fourth payment goes to 7, which pays 0 and retains one
source unit. Neither source ticket has an individual claim on that
remaining unit. Between this acknowledgement and 0's payment back
to 7, no input or issue touches 7. The returning unit makes two.
Now 7 pays the vacant task station 16. With only four units at 18
the first three payments still occur. Nothing else can move.

In the vacancy control 3 starts the journey by paying 0. Observer 0
can distinguish the new payer. Every later ticket, including its
labels, agrees through the return to 7. The full journal of 5 agrees
too. The single return now fills the vacant trap. These controls
identify the work enabled by the stored occupation.

## 2a · What the detector reads

Follow the surplus from 0 to 5 to 12. Before returning to 5, station
12 can pay either or both branches. The branch through 27 can visit
46 and the one through 25 can visit 42. Each branch pays back to 12.
Then 5 pays 14, receives its reply and pays 0. That receipt makes 0
pay 7. In each preparation a unique payer has spare work at each
stage. The [reader](check.py) reconstructs the chain by matching
tickets and checking solvency, keeps the two branch choices separate
and checks the recorded payload at 16.

Use the first receipt at 16. With both branches set to visit their
leaves, the ordinary opening at placement 1 gives the same packet
for all three readings at 12. We selected placement 709606 because
its ordinary source draw puts labels on 42 and 46. This selection
is part of the apparatus. It leaves the path unchanged.

| Receipts at 12 during storage | Leaves visited | Placement 1 | Selected labels | Fifth label muted |
| ---: | --- | ---: | ---: | ---: |
| 1 | none | 0 | 0 | 0 |
| 2 | 46 | 0 | 16 | 0 |
| 3 | 42 and 46 | 0 | 18 | 2 |

The selected packet distinguishes all three counts in this setting.
The label on 46 alone distinguishes the first two. Bypassing both
leaves erases the distinction. The packet carries a record of places
the return signal visited.

## 2b · Which intervals agree?

Across every successful exposure, 5 reads 0's credit as 1 on all
three of its own receipts. On its two receipts 0 reads 5's credits
as 0 and 3. Count the transfers from 0's first receipt to its second.
There are six along the basic path, two more for each excursion from
12 and two more per visited leaf. All five lengths from 6 to 14 in
steps of two occur. Each starts and ends inside the quiet occupation.

For each setting, a separate ordinary stock-six settlement with the
same hands supplies the first two intakes and their outgoing payments.
The [delay calculation](../CLOCK.md) on the selected contacts gives
one common round trip up to a change of units. There is also a direct
proof. A station that starts by issuing three has two spare units
left. With at least one paying neighbour it can issue three again
after the first intake. The other lane hears from every neighbour
before its first issues and can pay all three doors after each of its
first two intakes. Across each contact there are immediate matches
from the latter lane's first intake to the former's first, from there
to the latter's second and from there to the former's second. The
two intake gaps on that contact both equal its round trip. A station
has just one such gap. Connectedness propagates it to every contact.

The equality is a calibration on those books. Applying the same
unit to the free exposure gives one consistent comparison. The
following two tests show why a credit at 12 or the packet at 16
alone cannot supply a duration.

* A single long excursion and two short ones both give length ten.
  Station 12 counts two receipts in one and three in the other.
* Keep 27 visiting 46 and let 25 return directly. Two receipts at
  12 give length ten and three give twelve. The complete journals
  of **0, 5, 7 and 16** agree across this pair for both priorities
  in all three label settings. Any estimator with only those four
  journals must return the same answer for the pair.

These preparations separate an occupied trap, a timing signal and
a remote task. The signal travels outside the trap. An oscillation
of the stored unit, an independent proper-time reading and a rest
energy remain open. The final repair law remains open.

[Plan](PLAN.md) · [Books, settings and fingerprints](books.json.gz)
· [Acquisition](acquire.py). Run `python3 -IBS check.py` here for
the record checks. Use `python3 -IB acquire.py` with NumPy and the
native Linux service to repeat the 72 calibrations and 216 free
exposures. Each traversal is checked in reverse order. The scalar
executor also checks every free exposure.
