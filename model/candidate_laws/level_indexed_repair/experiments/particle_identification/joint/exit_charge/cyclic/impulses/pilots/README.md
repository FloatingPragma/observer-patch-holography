# A catcher distinguishes one extra return

**On the first exchange with the middle station, the catcher can
tell a direct arrival from a round trip and from a blank.** The
same rule worked in all 3,828 eligible trials on complete Levels 1
and 2. Two differently powered clocks agreed on the extra mark.
Both use the service rhythm of level-indexed repair v0.1. The
duration of a mark in proper time remains open. The final law has
yet to be found.

## 2a · What the catcher needed

On Level 1, station 0 pays 7. Either 7 pays catcher 4 immediately,
or it pays 2, receives a payment back from 2 and then pays 4. In a
blank, 0 receives no launch grant. Start the ring with one resident
at each station, the catcher empty and the two clocks funded together
with the launch. The apparatus sets the five initial doors in the
[plan](PLAN.md). After the opening, ordinary service runs to clearance.

At the first exchange with 7, station 4 asks two questions.

1. Did I pay 7 first? If so, close the window as a blank.
2. If 7 paid me first, had I already spent anything? A prior payment
   means a return. Otherwise the arrival was direct.

Silence leaves the reading open. This test needs only the local book
with the payer and payee identified. It uses no grant label, clock
rate, priority comparison or later event. The blank verdict applies
only to the specified source-off control.

## 2b · Compare the clocks and the guide

One neighbour P pays from a reserve of ten. Another neighbour S starts
with one resident. Two pumps with seven units each pay S twice in their
first two full turns. S sends its first and fourth issues to the catcher.
In the original mounting, P and S are 19 and 45 or the reverse. Repeat
from source 13 through 14 to 11, with 9 as the turnaround and 28 and
50 as the clock pair. On the bounded Level 202 chart the corresponding
routes are 32670721 through 33358336 to 33358343 and 33360896 through
32674305 to 32674310. The [books](books.json.gz) give each roster.
One assignment would need a pump at drain 33358365 and was excluded.
The Level 202 words agree at collar widths six and nine.

For the separate clock check, count each clock's marks before the
middle station pays the catcher. Subtract one if that clock has higher
intake priority than the middle. For P also subtract the source address
modulo two, a supplied phase calibration. In all 42 direct flights both
corrected counts were zero. In all 42 returns both were one. These
include all six intake orders per mounting. On the active route the
source, middle and turnaround books confirm the contacts through the
issue to the catcher. The Level 202 return contacts agree with the
[priced experiment](../../../return_clock/README.md). Prices after the
clocks are added require their own measurement.

**Separate funding leaves room for feedback.** In 30 of the 42 returns
S received a payment from the catcher before sending its second mark.
The two pumps alone supplied enough to issue that mark. S issued it
after five incoming credits in those 30 cases and after four in the
other 12. An instrument that simply counts receipts at S would give
two different readings.

## 1 · What breaks the comparison

The [six apparatus settings](acquire.py) give 756 trials including
controls. Each active arm has 42 settings per apparatus.

| Change | Result |
|---|---|
| Remove both clocks | All 42 returns look direct to the first-exchange rule. |
| Keep P alone | 24 returns look direct. |
| Keep S alone | All 42 returns look direct. Twelve blanks look like returns. |
| Aim the catcher at the middle first | Both raw dates still agree on all returns. The catcher has already paid into the route, so the rule rejects all 42. |
| Delay S by two doors | In every return the corrected S count is zero while P gives one. |

For the twelve false detections, the [reader](read.py) follows a pump
payment back into the launch path. Pump 22 pays 17 twice, then 17 pays
0. In the other mounting pump 55 pays 48 twice, then 48 pays 13. Both
set off the full return with no source grant. With both clocks present
the catcher closes the blank window first.

## Transfer across complete spheres

We chose the first-exchange rule after seeing the original 126 two-clock
trials. We then [fixed it](TRANSFER.md) before the [whole-sphere
series](whole.json.gz). For each ring use both launch sides, both
assignments of P and S and the three source choices. Reverse intake
priority on the second assignment and vary the other doors by address
and mounting. Four Level 1 assignments lack a working pump. They cost
twelve trials. Every eligible trial settled.

| Sphere | Rings | Correct first exchanges | Correct dual dates on active flights |
|---|---:|---:|---:|
| Level 1 | 42 | 492 / 492 | 328 / 328 |
| Level 2 | 278 | 3,336 / 3,336 | 2,224 / 2,224 |

Twelve trials reuse the original Level 1 ring. The other 3,816 use
different rings. Neighbourhoods overlap. These are finite counts with
no independence assumption.

The [independent calculation](transfer.py) starts each unfixed door
in all three positions. At each service it retains every possible
local stock and door. A payment is required if every retained state
sends it, possible if any does. Each receiver admits every count from
the required total through the possible total. This can add spurious
histories. By induction it preserves every legal one because the two
lanes alternate and incoming priority only permutes receipts.

Write d for the first service of the middle after the source can pay.
Both clocks pay the catcher at d. P also pays once earlier for an odd
source. A direct arrival meets these marks before any expenditure.
On the other two arms the catcher spends outward at d+1, and both
clocks pay again at d+2. The return meets the second pair. On a blank
the catcher pays the middle at d+3 before receiving from it. The
bounds force these contacts for every other initial door and intake
priority on the enrolled mounts. The indices describe a proof of
contact order. The observer never reads them as time.

Run `python -IBS read.py` and `python -IBS transfer.py` here to check
both archives. With NumPy and a C compiler, `python -IB acquire.py` and
[`python -IB whole.py`](whole.py) reproduce the native words.
