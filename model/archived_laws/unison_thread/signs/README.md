# Can a different first turn leave the repair order intact?

**Yes, for a bounded interval.** On two ordinary L3 starts we
predicted unchanged appointment lists through write 11 under
specific swaps of first offers. Whole changed settlements
confirmed both. Later the paths diverged. A [new ordinary sphere](WAVE.md)
also distinguishes a surface wave prediction from two shared
waveform alternatives without using any swap.

[Selection plan](PLAN.md) · [Initial counts](selection.json) ·
[Forecast extension](PRIORITY_PLAN.md) · [Rankings](priority.json) ·
[Closing checks](shifts.json) · [Reproduction](REPLAY.md)

## 1 · 2b · A sufficient condition on measured contacts

Use the first 22 writes of all [eleven ordinary Compass
settlements](../compass/view/manifest.json). At seal, 0 and
the last home agree on the delivered words. Each reporting
origin uses $\pi/(6\log3)$ per active write. We align local
records by origin label. No time of flight is assigned to
a contact slot.

At a first contact with an even entering total, swapping which
offer is larger leaves both outgoing loads unchanged. It can
reverse a turn of the measured link. In Thread that can affect
later closing readings, which rank new contacts. So require
the following additional check for every write k from 2 to H.

> Every edge at most k−1 steps from a selected edge must have
> equal loads at its ends at the start of k. One step can stay
> or move between edges on the same corner loop.

**Induction.** On 1 every word stays the same and the first turn
can differ only on a selected edge. A [force update](../../unison_loom/connection.py)
uses only loops incident to its own edge. If the gains agree it
can enlarge the support of a field change by at most one step.
On k the only previous closing readings that could have changed
are therefore in the stated set. The [priority score](../../unison_shuttle/law.py)
is zero at equal loads, regardless of the closing value.
Other scores are unchanged. Thus all appointments remain as
before. Both new offers on an edge receive the same electrical
shift, so the larger one stays larger. With the same fresh draws
this preserves all transfers and the consent decision at k.
The hand and the detector answers do not feed that decision.
This closes the induction, in exact arithmetic with distinct
offers. The replays check actual winners as well.

The argument applies jointly to any subset passing the check.
The [selection](select.py) uses only words, geometry and partner
lists and stays fixed under the allowed swaps. It uses **later
measurements** to certify a prefix retrospectively. It cannot
tell a home in advance how long it will be protected.

| Through write | 1 | 2 | 3 | 4 | 5 through 22 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Eligible first comparisons | 6,198 | 962 | 22 | 1 | 0 |

## 2a · A less conservative comparison with the actual meters

For each of the 22 signs safe through 3, take the original
opening differences, words and measured closing meters.
For the original turns and the proposed single reversal,
calculate each electrical response with the common gains.
Add their **difference** to the delivered closing meter.
This preserves its observed error. Predict every home's next
appointments. Stop at the first changed list. [Two calculations](priority.py)
check propagation and priority. The smallest nontrivial local
score separation tested was 0.00021779. This is a numerical
check for specified inputs. The stronger support proof needs
no such numerical margins.

Of 22 comparisons, **12** reach 7 and **6** reach 11 in
this calculation. Two were tested by full repairs. On the
first start the extended forecast is retrospective. The second
start and its prediction were fixed before running its swap.
There is one unprotected control. Changing the offer order
leaves both offer values in place as an unordered pair.

| Start and edge | First differing word | First differing appointment | Original active writes | Changed active writes |
| --- | ---: | ---: | ---: | ---: |
| [L3-1573001, 738](view/receipts.json) | 39 | 39 | 622 | 1,310 |
| L3-1573001, 2, odd total | 1 | 2 | 622 | 246 |
| [L3-1573002, 503](long/receipts.json) | 16 | 16 | 75 | 93 |

Both changed closing shifts up to the appointments at 11
agree with forecasts within $3\times10^{-14}$. There is no
claim about complete schedule invariance. The original and
changed preparations give different later paths. Both legal
orders within each new preparation give identical results.

## What the instruments resolve

[First window](results.json) · [Longer window](long.json) ·
[Single-record plan](ONE_PLAN.md) · [Score](one.json)

Compare both complex loop traces by distance in corner steps
from the two incident corners. At distance r no response is
possible before write r+1 while transfers agree. In the second
experiment the measured change has Euclidean norm 0.1754 one
step away at write 2 and 0.02605 two steps away at write 3.
Earlier differences there vanish. The surface forecast agrees
with every measured difference to within $1.1\times10^{-13}$
through 11. Shared errors cancel. With independent detector
errors the whole outside separation would be only **1.22**
standard deviations across the two histories.

Finally score receiver 0 on **only the original 1573002 history**.
The control changes the sign at edge 503 in the prediction.
For the 640 other corners, all four real coordinates and eleven
writes, let d be the predicted difference and m the midpoint.
The unit variance score $d\cdot(Y-m)/(\sqrt3\|d\|)$ has means
+0.863 and −0.863. The measured score is +0.963. Its one-sided
tail under the control is **0.0339**, above the planned 0.01.
The single-record test does not separate these two signs at
that threshold. This is distinct from testing the [whole
pattern](WAVE.md). Neither check gives a speed, physical depth,
particle identity or gravitational source.
