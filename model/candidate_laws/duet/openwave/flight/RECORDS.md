# Which meetings start a new face payment?

**In five of the 128 free flights, every face was stable before
cancellation and one unit was paid afterward.** Of the 265 units
observed in the causal future of cancellation, 260 occurred on
flights where a face could already pay before the meeting. Those
payments require a separate comparison to identify the effect of
cancellation.

[Duet L0](../../SPEC.md) · [Original journals](journal.json.gz) ·
[Reconstruction](trigger_records.py) · [Counts and examples](trigger_records.json)
· [Payment balance](BALANCE.md)

## 2a · What the observers recorded

Use the [128 releases from 0 and 13](FREE.md). Start with the
two meeting participants and trace their earlier questions
backwards. At every shared question include all participants'
earlier questions, even when the action failed. This defines the
past without ordering disjoint events. Compare the records in
that past with the same records plus the meeting.

Start with blank signed edges. On each odd move of sign $s$ from
slot $a$ (0 at the lower address, 1 at the higher), the lower
home gains $f=(2a-1)s$. Increase the edge $e$ by $f$ and check
the recorded bill $1+2ef$ using its incoming value. On each
paid face with oriented vector $c$, subtract
$\operatorname{sign}(c^Te)c$ from the edge vector and check
the credit $2|c^Te|-5$. At the meeting the lower home gains the
negative of its incoming sign. Updates with no common home
commute. The reader matches all 128 signed endpoint lists and
the balance $E_{\rm after}=5+L_{\rm outside}$ throughout.
No payment in this sample is incomparable with cancellation.
The [order control](ORDER.md) shows why that qualification matters.

A face is stable at $|c^Te|\le2$. The 51 flights with all faces
stable in the past give these outcomes in whole units.

| Earlier edge energy | Meeting change | Later payments per flight | Flights |
| ---: | ---: | ---: | ---: |
| 4 | +1 | 0 | 27 |
| 5 | +1 | 1 of one unit | 5 |
| 6 | −1 | 0 | 19 |

Each of the five meetings enabled two faces. Only one paid.
These are the actual recipients, with the release numbering of
the archive and the recipient's ready count through payment.

| Release | Meeting | Paid face | Recipient | Tick |
| ---: | --- | ---: | ---: | ---: |
| 21 | 7–16 | 2 | 12 | 52 |
| 33 | 7–16 | 11 | 16 | 44 |
| 45 | 7–16 | 11 | 4 | 99 |
| 101 | 9–19 | 8 | 13 | 53 |
| 111 | 9–19 | 1 | 19 | 208 |

All five started with a double at 0. These counts alone give no
conclusion about sign preference. Across the 77 other flights,
one to five faces were already active. The meeting enabled an
additional face on 39 flights. In 9, 25 and 75 it instead removed
the only available release, leaving no payment.

| Earlier active faces | Flights | Flights with later credit | Later units | Flights enabling a new face |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 51 | 5 | 5 | 5 |
| 1 | 44 | 41 | 93 | 34 |
| 2 | 24 | 24 | 101 | 5 |
| 3 | 6 | 6 | 44 | 0 |
| 4 | 2 | 2 | 13 | 0 |
| 5 | 1 | 1 | 9 | 0 |

## 1 · Hold the pair in place

As a control, omit the meeting and hold loads fixed. Starting at
each reconstructed past, follow **every** possible order of
productive face repairs to stability. Each repair reduces the
nonnegative integer edge energy, so this enumeration terminates.
It gives possible totals under an intervention. It assigns no
probability to the orders. Repeating it with the meeting included
gives a unique total on each flight, equal to the observed one.

Without the meeting the aggregate can range from 207 to 228 units.
Sixteen flights admit more than one total. The actual total exceeds
every control value on 33 flights, equals every value on 86 and is
two units below every value on five. The remaining four allow a
tie or an increase of two. For instance, release 34 paid ten units
against six or eight in the control.

The comparison measures changes to the release of previously
stored work as well as the meeting's contribution. Its excess is
not a measurement of emitted radiation or a particle rest mass.

Run from the repository root with
~~~sh
python -m model.candidate_laws.duet.openwave.flight.trigger_records
~~~
