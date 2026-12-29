# Two gaps predict the exact tickets that meet

**The two payments predicted at 123609 arrived together on both
tested passages from 123594.** The first time, 123596 made its
46th payment to that receiver and 123614 its 47th. On another
opening the two numbers were 48 and 50. Both predictions use
records outside 123609. The same readings follow on the
complete spheres from Level 9 through 202 with the specified
local openings.

This is level-indexed repair v0.1. The final law remains open.
[Plan](JOINT_PLAN.md) · [Payment test](joint.py) ·
[Physical windows](joint_transfer.py) · [Sign test](joint_sign.py)

## 2a · Why two branches meet

On [the earlier records](GAPS.md), the first detector lost
one branch whenever the only payer was itself the withheld
neighbour. Going back one contact required that neighbour's
book. A search using all the completed books found a reunion
on Level 2 seed 83103, at credit 1354 of 0. The gaps went
through 7 and 2 on one side, 33 and 38 on the other. Both
reached 37, which received only payment 486 from 60.
The next intake included payments 469 from 2 and 475 from 38.

Here is a test that can withhold the meeting station throughout.
Call the starting station x. It has no reserve and receives one
payment. It pays c and skips a and b. Require c to answer
immediately and x to receive all three payments on that return.
All three payers' dispatches now have a common appointment.
Use those numbered tickets to find the corresponding intakes
at a and b.

At a require two receipts and zero reserve. Its previous last
door points to d, away from x. The station misses d. At the
next intake at a require a payment from d. Read the intake
immediately preceding that issue at d. Require two receipts,
no reserve and a previous last door to y. Repeat on the other
arm through b and e. Both must give the same y. Use six
distinct registers, with c different from y.

| Appointment relative to the intake at x | First arm | Second arm |
| --- | --- | --- |
| 1 | a lacks x | b lacks x |
| 2 | d lacks a | e lacks b |
| 3 | y lacks d | y lacks e |
| 4 | d receives from a | e receives from b |
| 5 | y receives from d | y receives from e |

These numbers order the proof. Only matched tickets and local
book entries enter the detector. Why is the timing fixed?
The direct return through c proves that x pays both a and b
as early as possible after the split. This fixes their next
intakes and therefore locates the replies from d and e.
Each arm's next ready door points to the neighbour it missed.
The new payments from x therefore force payments from a to d
and b to e, which in turn force the payments to y. Each
payment comes at the next opportunity on that arm.

If d ends its short intake at credit K, it issued
$N = 3 + K - 2$ payments before that intake by the zero
reserve condition. Its last issue was to y. In a cyclic
three-door stream the last side has been paid exactly
$\lceil N/3\rceil$ times. The next payment to y therefore
has ordinal $1 + \lceil N/3\rceil$. Use e's own credit for
the second number. Both predictions precede reading y.

## 2b · Opening the meeting book

We used [12 fresh settlements](joint.jsonl.gz), four per domain,
seeds 83301 to 83304. Start anywhere inside the saved panels
with one receipt and no reserve. Count every start including
late cases with too little evidence. Repeat each eligible
selection with y removed. Match both predicted ordinals
in the held book and require one intake. As a control, advance
the first arm's ticket by one. It must fall outside that intake
because a payer can use a side only once per dispatch.

| Domain | Starts | Readable pairs | Outside panel | Sole earlier payer located | Exactly two receipts at meeting |
| --- | ---: | ---: | ---: | ---: | ---: |
| Whole Level 1 | 49,943 | 7 | 0 | 5 | 2 |
| Whole Level 2 | 298,514 | 47 | 0 | 34 | 10 |
| Bounded Level 202 | 373,897 | 31 | 2 | 24 | 10 |

**All 85 readable pairs matched.** The control missed all 85.
In 83 pairs the ticket numbers differed. These are rare
conditional forecasts in overlapping records. The control checks
the appointment, and supplies no independent estimate of binding.

The earlier gap needs its own witness. Search for the other
payer's positive ticket by the [signed path rule](GAPS.md)
from each arm, still withholding y. In 57 cases both searches
identified the same ticket. In six cases one search succeeded.
Every located ticket was the sole receipt on the immediately
preceding intake. The other 22 earlier opportunities may have
been silent.

### Same experiment on complete spheres

We first located four cases on seed 83401 near physical home
65535. We then held out seeds 83402 through 83405 and kept
the detector fixed. The four fresh openings gave respectively
2, 2, 0 and 4 cases in 9,696 starts. All eight meetings and
all eight earlier single receipts matched. Both arms located
each earlier receipt. All eight shifted controls failed.
The last three half-services were withheld from selection.
One of the eight meetings required those additional records.

| Seed | Start at 123594 | Only ticket to 123609 on earlier intake | Pair from 123596 and 123614 | Other payer | End credit at 123609 |
| --- | ---: | --- | --- | --- | ---: |
| 83402 | 104 | 123586 (48) | 46 and 47 | 123586 (49) | 142 |
| 83405 | 111 | 123586 (51) | 48 and 50 | 123586 (52) | 150 |

The arms begin at 123599 and 123611. Register numbers equal twice
the physical home number plus the lane. Each arm has two
intermediate registers. We observed a repeatable pattern of
arrivals. The bookkeeping does not assign a persistent identity
to either unit through that meeting.

The [locality argument](PASSAGE.md) applies with a new certificate.
We settled radii 144 and 150 in opposite work orders with
ordinary stock four and placement one. The detector used the
inner 37 crossings through half-service 103 and the reader
allowed three more for scoring. Since $37 + 106 < 144$, neither
exterior can affect those words. All interior contact lookups
terminate in the last eight subdivisions. The protected
locations miss this region from Level 9 through 202. Thus
matching the local hands by physical address gives identical
records on all those spheres. The certificate covers this
finite interval. It puts no restriction on later collective
excitations or on the physical scale of the contacts.

## Could a wider detector carry the sign?

Only the bounded Level 202 chart here has the
[specified family of grounded ternary meters](../../particle_identification/families/face_returns/bounded_charge/README.md).
For the two omissions, the opening shortfall is −2q(x).
After the split, x keeps q(a) + q(b) − 2q(x). The next
changes at a and b are q(d) − q(a) and q(e) − q(b).
Finally d and e keep q(y) − q(d) and q(y) − q(e).
At y the two missing inputs count as −2q(y). These readings
sum to the initial value modulo three. They account only for
these omissions in the selected intakes.

Require a nonzero opening value. For all contributions to
remain within one contact of the moving front, the residue
at x must vanish by the second step. Those at a and b must
vanish by the meeting. To confine everything to the occupied
sites, the two last residues must vanish too. For two contacts
only the residue at x must vanish. The reader checks that
x and y are three contacts apart and enumerates the exact
image of the 62 free coefficients on the six names.

Of the 24 confirmed earlier gaps on the bounded chart, none
admits even the one-contact reading in this family. Three allow
two contacts. None of the three keeps the same nonzero weight
at x and y under that condition. On the fixed meter 19 starts
read zero and four leave a trace at x. The remaining case is
seed 83301, credit 478 at 2383. In the order x, a, b, d, e, y
the sites are 2383, 2536, 2230, 2379, 2083 and 2226. Their
weights are −1, +1, 0, 0, +1 and 0. The wider reading is entirely
on earlier stations when the two omissions meet.

This excludes a particular account of how a sign moves. It
leaves other meters and larger excitations open. No electrical
coupling, spin, proper duration or rest energy follows.

## Replay

Run `python -IBS joint.py`, `python -IBS joint_sign.py` and
`python -IBS joint_transfer.py` here under Python 3.11 or later.
With NumPy and a C compiler, `python -IB gap_books.py --joint`
repeats the small and bounded settlements. Use
`python -IB joint_sphere.py` for the
[physical neighbourhoods](joint_sphere.jsonl.gz).
