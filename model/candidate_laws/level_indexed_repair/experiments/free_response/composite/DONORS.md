# Can another preparation give the double-release report?

**Yes. On Level 202, observer 32677156 can recognize two grants at
32674362 on a fixed guide. If 32674347 can also start facing 32674362,
a grant at each gives 32677156 the same report.** Both preparations
supply the same total sign against one common opening. They disagree
on who received the grants.

This [planned test](DONOR_PLAN.md) changes one initial direction in the
[unknown-gap experiment](ORDERS.md). It uses level-indexed repair v0.1.
The final law remains open.

## 2a · What the four detectors see

Call 32674362 W, 32674347 V and 32674357 Z. In the example the first
pair is 32677318 and 32677152, the next pair 32677154 and 32677156.
Compare WW to one grant at W and one at a neighbour, V or Z. Set that
neighbour's first door towards W. Its next door is precisely its
original starting door. Run the two grants together, or fund the
neighbour and let it pay W before funding W.

Across the ten layouts, two lengths, two priorities, two neighbours
and two timings, all **160 comparisons** preserve both pairs' ticket
bytes and retained pages. On the original five marks, only W and the
extra payer have different local tickets. The second detector on each
arm still receives the W,C page by C on credit one. When the neighbour
pays first, every subsequent payment agrees with WW relative to the
second admission, even in the service calculation. That calculation
supplies no elapsed observer time.

## 1 · Where the missing sign went

Use units of X's stock price modulo three. W has price −1. V and Z
each have stock price zero. The [meter](../../particle_identification/charge/README.md)
also prices the next door. On a payment from D to W, D loses stock
price \(q_D\) and must lose total price \(q_W\). Its door contribution
therefore changes by \(q_D-q_W\). For either extra payer the door
towards W costs \(q_W-q_D=-1\) relative to its original successor.
The Level 202 [check](donors.py) also compares the calibrated door
offsets directly.

| Preparation | Grants alone | Initial change of door | Sum against the WW opening |
| --- | ---: | ---: | ---: |
| WW | +1 | 0 | +1 |
| WV with V facing W | −1 | −1 | +1 |
| WZ with Z facing W | −1 | −1 | +1 |

Each alternative adds exactly one paid edge from the neighbour to W.
It restores the neighbour's resident count and first door. The total
in the last column follows from these local payments and the opening
calibration. Merely summing the grants would give the wrong comparison.

## 2b · What remains indistinguishable

On the shorter Level 1 route under the first priority we moved the
marks through all 638 placements of up to five distinct individual
inks on the ten residents. For simultaneous WV **none** separates
the two reports from WW. W pays U before V pays W. When W then
pays V, V ends with the union of W and V's initial inks in both
preparations. If both were marked, V makes its own original at its
first credit in either case. This takes precedence over a page from W.
If fewer were marked, neither brings a pair page. The payment from
V to A therefore carries the same report. Subsequent receivers see
the same local order. A timed third signal falls outside this test.

For Z the result changes. Exactly the 256 placements marking Z
distinguish the simultaneous substitution. Its ink can enter the
outgoing report through W and V. Z never pays in the WW comparison.
This is a positive control for the experiment's ability to detect
an extra donor.

The common price in the table does not make the reports a universal
meter. In the simultaneous XZ control, X pays K and Z pays out.
[Neither touches V](gaps.py). No payment returns from the arms.
Changing V's initial door alone therefore changes the common price
without changing a single ticket or retained page. A reading of
that door or a challenge that exercises it is needed to exclude
this alternative. Neither the repeated report nor its three-valued
price establishes electric charge or identifies a particle.

## Reproduction

Run `python -IBS donors.py` here to check the [books](donors.json.gz).
Run `python -IB send.py --donors` with NumPy and a C compiler for
[acquisition](send.py). Both Level 202 collars must agree.
The [original guide](ORDERS.md) gives the calibration limits for
each sphere and the two launch arms.
