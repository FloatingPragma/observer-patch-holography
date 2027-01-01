# Which of Ada’s payments carried the echo?

**2b · Complete Level 4, stock four, seed 1477.** Ada asks observer 25
about her receipt 2,439. Her next payment is issue 2,442. It cannot win
this race under **any** receiving priority. Two other issues reach the
first qualifying intake at 25.

| Receiving priority | First issue to get through | Ada’s credit at issue | Credits before issue | Credits from issue to return group |
|---|---:|---:|---:|---:|
| Ordinary | 2,446 | 2,444 | 5 | 7 |
| Reversed | 2,443 | 2,441 | 2 | 10 |

Both replies reach the group beginning at Ada’s 2,451. Even subtracting
the credit at launch gives different readings if the partner takes the
first qualifying message. By the **close** of that intake, 25 knows Ada’s
2,444 either way. Using this newest mark gives seven in both cases.

## Which readings transfer?

Keep the [26,608 calls to eight partners](REORDER_PLAN.md). Match each
payment by directed contact and ordinal. At threshold s let k be Ada’s
mark on the partner’s first qualifying receipt and K the newest mark
in that intake. Let a be the first credit in Ada’s returning intake.
The credits count entries on Ada’s book alone.

* With fixed priorities the signed books select one launch issue for k.
  It follows Ada’s first eligible payment on 9,972 ordinary calls and
  10,958 reversed calls. The gap k − s ranges from zero to 22 credits.
  Reversal changes the selected issue 4,379 times and k 1,545 times.
* **Each of K − s and a − K survives every change of receiving priority.** The
  [intake argument](REORDER.md) fixes a and the incoming marks as a set.
  Their maximum fixes K. This comparison changes the question to the
  mark held before the partner can reply. K − s ranges from zero to
  22 credits, a − K from one to 120. Reversal changes which issue
  delivered K on 3,038 calls.
* Across all priorities, 9,583 calls admit several outward paths to
  the first qualifying receipt, 4,770 several launch issues and 1,563
  several launch credits. On 8,734 calls Ada’s first eligible payment
  cannot win. Restricting attention to K leaves 3,477 calls with
  several possible launch issues.

## Why these are the possible paths

The [stamp counter](../../../service.c) keeps the first copy of a mark
until it receives a larger one. Trace the **exact** delivered mark back
through the paid issues. Each relay must have taken it from its first
intake containing that mark. All equal suppliers in that intake can
win a tie. Later copies cannot replace it. With fixed books take the
first supplier at each step.

Allow each observer to permute its incoming slots. Each qualifying
payment in the partner’s first intake can go first. Each path found
by following the ties backwards visits a relay at most once. A second
visit would require the relay to learn the same mark for the first
time twice. So one can put the chosen supplier first at each relay
independently. This attains each path for the individual call. A single
priority choice need not realize choices for several calls together.

**Direct control.** On 3,338 separate calls to neighbour Bea, using
only their two direct doors gives a later return receipt six times in
ordinary priority and 66 times in reverse. It misses the return intake
six times in each. Relays matter even to neighbours.

Every increasing clock dating compatible with the books gives these
counts. Ada issues after k and before k + 1, so the wait from s lies
strictly between the dates of those credits minus the date of s.
Even zero credits allows a wait. A group may contain other traffic.
The [constant flight times](README.md#what-a-fixed-travel-time-can-still-explain)
remain compatible with the records.

Run `python3 -IB launch.py` with NumPy and a C11 compiler. The
[reader](launch.py) checks both signed histories against their
archived digests. [Counts and ranges by partner](launch.json) include
the wait histograms starting at zero.
