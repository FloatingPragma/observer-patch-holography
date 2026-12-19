# Can each centre read all four seats on an ordinary history?

**Home 201 and home 262 each recover the same four-way result 50
times on L3-1513001.** One extra active write suffices. On a selected
trial, each uses only its last two local comparison words and its own
next appointment order. Shared records certify which trials qualify.

[Original comparison](../seat_stock/OBSERVED.md) · [Receipts](receipts.json)
· [Reader](read.py) · [Measurements](results.json) · [Controls](test_repeats.py)

## 1 · Eligibility without looking at the three winners

Use the settled ordinary histories from the [four-seat
survey](../seat_stock/data/manifest.json), with no additional repair
or intervention. This is a retrospective search. Select the middle
comparison between H and P on active write t. Both homes have one
comparison left, each with a different single partner, I and J.
Both those contacts are last for both participants. Of H and P one
is single and one differs from a single by $q=+1$ or $-1$ just
before meeting. For a readout at H also require

* P is middle in H's *initial* ballot.
* The remaining neighbour of H, visited first on t, finishes single.
* Some home outside H,I,P,J finishes with deviation $-q$.

The three tested comparisons only affect their four homes in this
write. All four inputs and outside conditions are fixed even with
these three winners covered. Regardless of the winners, the branch
ends with one deviation q. The opposite deviation elsewhere therefore
guarantees the next active write by the
[consent rule](../../chime/sphere.py). No selection on survival at
a future write is needed.

The appointment order is determined before the new offers. Under the
ordinary fresh, calibrated draw law the central choice and the terminal
choice on the occupied side give each seat probability $1/4$, conditional
on the past and the unaffected draws on this write. This statement holds
for each such opportunity. A previous result can affect the number and
timing of later ones. We selected a frequently repeated chart on these
same data. The 50 outcomes conditioned on their count and the chart
selection have no general independent sampling guarantee.

## 2a · Local reading, one write later

A word $27a+9b+3x+y$ records the two incoming and two outgoing loads,
home first. Use the outgoing load at H from the middle comparison.
If the deviation came to H or stayed there, its last word gives H or
I directly. Otherwise H and I both finish single. Compare the position
of P on H's next write with the middle slot.

The [appointment rule](../../unison_shuttle/law.py) gives both competing
links score zero. If the deviation reached J, P is also single and
the initial ballot puts P in the middle. If it stayed at P, its
score is $q C-1/2$ when P has lower address than H and $-q C-1/2$
otherwise. C is the closing reading on their shared link at t.
A nonzero score moves P to first or last. This is
[the middle-slot lemma](../seat_stock/SeatOrder.lean)
applied to both signs. An exact zero for a nonsingle P would make
this detector ambiguous. The continuous error model gives that event
probability zero. The smallest absolute relevant nonzero score on
the 50 paired comparisons was 0.00754766. The meter audits the
inference and need not enter the prediction.

| L3 history | Eligible rows for at least one centre | Both centres | Local reads | Wrong if P stays middle in the decoder | Most reads at one home |
|---|---:|---:|---:|---:|---:|
| 1503001 | 157 | 83 | 240 | 58 | 9 |
| 1513001 | 444 | 263 | 707 | 187 | 50 |
| 1663001 | 321 | 144 | 465 | 129 | 14 |

All 1,412 actual readings agree with the final seats. These are
overlapping reports, including both answers to the same fork. The
maxima use the three listed conditions and the four-seat appointment
shape only. Equal score controls change the reader and leave the
records alone.

## 2b · Matching the two reports

On the fixed row H,I,P,J = 201,206,262,268 the two ballots at the
centres are 203,262,206 and 263,201,268. The 50 eligible starts
span writes 77 through 4514, with 49 doubles and one vacancy.
Both deliveries give the same seats.

| Final home | 201 | 206 | 262 | 268 |
|---|---:|---:|---:|---:|
| Recorded count | 10 | 12 | 16 | 12 |

At each observer one write advances the modular reference by
$\pi/(6\log 3)$. No time within the write or common rate is required.
At 201 hiding the next order and taking P as middle loses all 16
cases at 262. At 262 it loses all 10 at 201. The information
in the additional order can resolve the previous twofold ambiguity.
At the fair preparation, for fixed inputs, the two-word report at
one centre has completion counts $(2,1,1)$ and mean openness
$\tfrac12\ln2$ on the four-seat register. With the extra slot
distinction each report fixes one seat and leaves zero openness
on that same register. The richer record can identify three
independent changes of the normalized seat weights. The ordinary
conditional law supplies the uniform distribution. It provides no
control of those changes or calibration of physical distance.

An observer looking for trials using only its own ballot order on
t and the odd middle input would admit 62 opportunities at 201 and
63 at 262. That test does not certify the shared conditions. The
local decoder applies at the agreed labels. No prediction of those
labels from either home alone is established.

The [delivery check](receipts.py) reopens the complete
[1513001 archive](../confirm_view/manifest.json), checks the three
file digests and rebuilds the commitments. Homes 201 and 262 both
seal at 4562, with the active history also delivered to 0 and 1279.
The compact packet retains the opening and closing readings on the
three comparisons in the stated contact order. The tests hide all
three winners before determining eligibility and check the selection
independently from the ballot.

## Replay

From the repository root in the [Thread environment](../REPLAY.md)

~~~sh
m=model.candidate_laws.unison_thread.seat_repeat
d=model/candidate_laws/unison_thread/seat_repeat
python -m "$m.read" | cmp - "$d/results.json"
python -m pytest -q "$d"
~~~

With the complete ordinary archive present, recheck both deliveries.

~~~sh
python -m "$m.receipts" ../runs/thread-L3-1513001/confirm | cmp - "$d/receipts.json"
~~~
