# What survives the trip to the clock detector?

**All twenty first returns in the [clock comparison](../../elapsed/INVERSE.md)
lose their vacancy or double on the second write.** The tagged hand
still reaches its detector. On other ordinary starts the same load
distinction returns intact, travels again and is read later.
Two of those histories permit a [clock test after return](../intact/README.md).
The [delayed meters](../wake/README.md) test what survives the encounter.

[Reader](follow.py) · [All paths](follow.json) · [Checks](test_follow.py)

## 1 · A finite prediction of the repair rule

Mark the initial hand at home A. [Relay](../../law.py) exchanges
the two hands whenever a unit moves. On an odd total the two loads
then swap, so the load accompanying the tag stays the same. The
only transfer on an even total balances 0 and 2 to two singles.
After that the tagged hand always accompanies a single.

The [trigger](../../../unison_thread/law.py) reads a hand precisely
when its home changed load at least once in that write and ends
single. The last crossing of a moving tag changes the destination
load. Thus a tag that arrives as a single must be read at that
close, even if it crossed several times. The [read](../../../unison_weave/law.py)
then resets the hand. This reasoning covers all 13 allowed local
input and output quadruples, independently of which odd winner
is chosen.

Suppose the original hand closes first at B distinct from A and
returns to A on write two without an earlier read. It must have
started on a vacancy or double and kept it through the first
close. It is read on return **if and only if** the two opposite
loads met on its path during write two. The read can take place
at a different contact from the meeting.

## 2a · What the records show

Trace the tag using only delivered reciprocal words and actual
appointment slots. Withhold the signs until checking the first
read and all earlier absences. Stop at that read or the last active
write. The [independent check](test_follow.py) follows all twenty
labels by permutations and the native trigger. Each acquisition
ran the actual L0 law to settlement with opposite service replay.
The reader verifies the shared record against all twenty deliveries
per sphere. The four earlier panels include 123 starts with fewer
than two writes. Counts of returns are counts of tags.

| Panel, 96 starts each | Read on return | Intact, read later | Intact to active stop |
|---|---:|---:|---:|
| [First](../../strings/random_receipts.json) | 10 | 12 | 4 |
| [Second](../../strings/validation_receipts.json) | 10 | 14 | 12 |
| [Clock control](../../elapsed/ordinary_receipts.json) | 6 | 15 | 14 |
| [Phase control](../../elapsed/circle_receipts.json) | 4 | 23 | 12 |

The twenty in the first column of the first two panels match
the complete [forecast paths](../../elapsed/forecast.json). Nine
start vacant and eleven double. Their [controlled repeats](../../elapsed/runs.py)
check that contact words and slots through the read match those
of the original path. The signs below are from ordinary starts.

* On 202612223 a vacancy goes 0 → 4 → 0. The last contact on
  that path balances it against a double. Home 0 reads −.
  On 202612511 the same route carries a vacancy home intact.
  It reaches consent on write two without this active read.
* On 202612278 the double goes 0 → 6 → 15. On the return it
  balances at 15 → 6. The tag then travels 6 → 0 on a single
  before 0 reads −. The sign already at 0 on write one was
  on a different hand.
* On 202612393 the double goes 0 → 1 → 0 intact. It balances
  on the third write at 0 → 4 and home 4 reads −.
* On 202612519 a vacancy follows 6 → 15 → 6 → 15 → 6.
  Home 6 reads + on the second return. The first return
  left the vacancy intact. Settlement comes on write 14.

## 2b · What the clock can time

Every home counts its own active writes at the reference interval
$\pi/(6\ln 3)$. The sign belongs to the receiving home. Matching
the full path needs the agreed records after delivery. Seal
measurements during delivery are outside this test. The
[two-return bound](../../elapsed/GRAVITY.md#two-returns-to-home-0)
assumes a calibrated stationary clock and that the **hand**
measures proper time throughout, including the encounter. It
cannot by itself time an intact massive particle throughout both
trips. A lasting collective excitation is still possible.

Run from the repository root.

~~~sh
python -m model.candidate_laws.unison_relay.latency.carrier.follow
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/latency/carrier
~~~
