# Can two observers use the same freely returning signals as clocks?

On four different launches, observer 72 saw two B arrivals between successive A arrivals. Observer 12 instead repeatedly saw two A arrivals between B arrivals. Both could identify who paid them. If every arrival counts as a mark of its source, their estimates of which source returns faster are incompatible in any constant local time units.

Choosing one incoming door per source gave both observers alternating arrivals. That choice survived two new combinations of launch sites. Every signed transfer on each release is compatible with equal periods on this detector, and with every period ratio strictly between 3/4 and 3/2. The records fix the interval and leave the value within it undetermined.

## What was released and what was timed?

On the ordinary, settled complete Level 1 sphere (seed 1901, stock four, placement 1), admit one surplus at an A site and one at a B site. Until both clear, all transfers follow ordinary repair. Each station keeps its own incoming and outgoing tickets. Match the sender's issue to the receiver's receipt, then follow a payment only while its funding is unique. Both paths remain identifiable to collection in all four principal launches. There is no a priori elapsed time assigned to a transfer. The two inputs are identifiable by their funding histories in these trials. Their classification as different particle species is open.

| Accepted incoming doors | 72's local order | 12's local order | Common ratio of A period to B period |
| --- | --- | --- | --- |
| All three at each receiver | ABBABBABBABBA | BAABAABAA | None |
| At 72, 45 and 65; at 12, 49 and 3 | ABABABABA | BABABA | (3/4, 3/2), both endpoints excluded |

A route survey selected launches (63,65) and (2,70). The frozen doors and origin labels also worked on the two publicly reserved crossed launches (63,70) and (2,65). The signed words on each trial reproduced when the native service enumeration was reversed. [Protocol](PLAN.md) · [Opening survey, admissions and signed books](books.json.gz)

## Which clock assignments can explain the books?

For a single receiver, put consecutive B marks at dates j and A marks at d + ir, allowing any phase d. Eliminate d from inequalities between adjacent unlike arrivals in its book. Observer 72 then requires 7/4 < r < 5/2 with all doors open. Observer 12 requires 1/3 < r < 2/3. These ratios are dimensionless. The discrepancy survives moderate irregularity. If consecutive A and B intervals can each vary from a positive source scale to K times that scale, four A intervals at 72 enclose seven complete B intervals. Two B intervals at 12 enclose three complete A intervals. A common ratio of the source scales consequently requires K² > 21/8, even with a different overall unit at each receiver. This bound concerns arrivals. Travel delays remain a physical alternative.

For the two-door test, require both observers' marked dates to extend to every matched issue and later receipt and every successive local entry. Each source may have a different phase at each receiver. Give its A marks period r and its B marks period 1 in a shared candidate dating. A path between two marks imposes a strict inequality between their phase offsets. Summing around each cycle of offsets eliminates those phases. Satisfying all these cycle inequalities suffices to assign dates to the finite set of events. The exact result is the interval in the table. Carrying the periods to clocks at rest requires an independent reading. [Exact finite calculation](causal.py) · [Ticket reader](read.py)

## Can the receiver distinguish two origins at the same total admitted work?

Observer 72 needed only its first two accepted receipts. At its own credits 554 and 555 it read AB on all four separated launches, AA when both grants came from 2 or both from 63, and BA when both came from 65 or both from 70. All four equal-dose single-origin controls were publicly forecast before acquisition. Observer 12 alone lacked that discrimination: its entire selected book, BABABA, was identical on a split launch and on both grants from 65. This establishes which preparation 72 can identify within this eight-case panel. The first letters do not assign a physical identity to each indistinguishable grant at a doubly funded site. [Equal-work forecast](EQUAL_WORK_PLAN.md) · [Native controls and signed readings](equal_work.py) · [Four withheld doubles](doubles.json.gz)

## What can fool the detector?

On all six single-grant controls, both inlet labels appeared at both stations. On a separate pair (0,32), every accepted two-door arrival at 72 and 12 came from 32 even though the meters admitted two-period datings. Alternation by itself cannot identify two sources. On (0,32), two stations that can distinguish both origins, 10 and 39, independently reproduce the all-door discrepancy. Their sharp intervals are (2,3) and (1/3,3/5). The observers and doors in this last comparison were selected from the route survey.

## Reproduce

With Python 3.10 or later run `python3 -IBS read.py` and `python3 -IBS causal.py`. With the candidate's native dependencies installed, run `python3 acquire.py` to replay all eleven original releases in both service enumerations. Run `python3 -IBS equal_work.py` for the cold comparison and `python3 equal_work.py --native` for the four doubled grants. OW-03 still requires the resting excitation to supply a frequency measured against its independently determined energy.
