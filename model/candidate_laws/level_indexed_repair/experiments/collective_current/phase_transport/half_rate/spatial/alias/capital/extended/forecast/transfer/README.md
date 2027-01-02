# One credit moves the companion payment one mark earlier

**2a · OW-03 and OW-30.** At 128 [appointments](PLAN.md) the far
reader can tell which of two successive intakes includes a payment from
its companion C. Its own outgoing jobs separate the intakes. Funding B
moves that payment forward when it was due at the later intake. The other
reader keeps its original pair.

| Copy | C pays only at the next intervening intake | C pays only at the following primary intake |
|---|---:|---:|
| Untouched, either reader | 128 | 128 |
| Funding on this arm | 256 | 0 |
| Funding on the opposite arm | 128 | 128 |

These are matched comparisons across 384 copies, with two readers per
copy. All 128 originally late payments moved forward on the funded arm.
All 128 originally early readings stayed early. The intervening results
were forecast. The following primary result was exploratory. The total
of one companion payment across the two intakes would hide the effect.

On bounded Level 202 the relays B → C → reader are 65178 → 65183 →
65180 and 65158 → 65153 → 64128. On complete Level 5 they are 2032 →
2039 → 2034 and 2046 → 2041 → 2018. The free companion bit y corresponds
to 1+y spendable at B. B first pays W. Its second payment reaches C if
it has that credit, and C then pays the reader. When already funded for
two, B spends the additional grant at its third door. Both clocks retain
their usual intervening then primary payers.

**Can the reader spend the earlier payment?** Yes. In all 768 reader
comparisons, between the two intakes the reader pays its primary payer
once. It also pays C exactly when C paid at the earlier intake. C's own
receipt confirms the return. Thus moving one payment forward lets the
reader finish a second job before its next primary mark. When C pays
late the reader receives that unit at the deadline instead. Across the
two intakes the reader always receives three units including the two
clock payments. This is a change in when a unit can be spent. The two
copies need no common elapsed clock for this comparison.

On the [untouched Level 202 releases](../../../../dates/README.md) the
blank calibration dates this return to C at three quarters of a primary
interval after the starting primary mark, for k from 1 through 5.
The last of the six marks would require one more intake at C beyond the
calibration window. No such date is assumed for the funded returns.

The order in [the price test](../PLAN.md) is absent here. A local
grant alone can change the timing of the reading its price forecasts.
This identifies a controllable credit route. It establishes neither a
work–frequency conversion nor a quantum phase.

Run `python3 -IB read.py` here. It matches the original cuts, checks
both endpoints of every internal contact in the 52 books at each step
and compares untouched continuations to the free archive. Each row of
[the record](responses.json.gz) gives level, scan, launch, appointment
and three copies. Each copy gives the funded station (null if absent),
total credit including collection and four sets of appended page bytes
in hex. Service boundaries audit the relay, with no time unit assigned.

Run `.venv/bin/python -IB path/to/transfer/acquire.py` from the repository
root with the original native setup to regenerate and compare the bytes.
It checks the grant at exactly one station, conservation after release,
unchanged parent arrays and the parent's free books through clearance.
