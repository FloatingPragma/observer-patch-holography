# Two payments meet again. Where is the sign?

**Receiver 32674364 can pay twice at its second credit. It and its
neighbour 32674355 each read −1. Together they recover the +1 launched
at 32674362, since the meter counts modulo three.** Two neutral
preparations give both receivers exactly the same journals. Adding one
other observer resolves that ambiguity. When the two payments leave,
the sign stays at the receivers.

These are prepared experiments on the complete Level 202 chart of
level-indexed repair v0.1. The final law remains open. The sign is a
[conserved three-valued reading](../../particle_identification/charge/README.md).
Its identification with electric charge remains open.

[Complete small spheres](LEVELS.md) give the same meeting but sharply
different freedom to assign its sign. The Level 3 guide admits competing
readings at fixed W. A Level 4 guide forces the pattern in the tested class.

[Five contacts](RANGE.md) is the farthest the two tasks can meet
with all signed changes within one contact of their receiver on this
meter. Four readers identify the intended launch with two marks.
Changing an opening can defeat that forecast.

[Opposite signs reach the same receiver](APERTURE.md) with one
fixed opening when the region extends two contacts and separate
donors are allowed. D can distinguish the launches even when all
nine other stations in the region leave an opposite sign possible.

## 1 · What comes together

The [one-unit exclusion](../../particle_identification/charge/transfer/second/extension/MEETING.md)
leaves a question about several available units. Give W two grants.
Each arm of the [planned guide](PLAN.md) takes six payments. At X's
second receipt all the available work is there. The smallest region
centred on X that contains every signed change reaches **one contact**.
The [two-walk bound](BOUND.md) excludes a single register holding
both tasks and the entire change for any length of flight from any of
the 36 charged starts on this meter.

| W | X | Y | Launched | X alone | Y alone |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32674362 | 32674364 | 32674355 | +1 | −1 | −1 |
| 32674394 | 32674410 | 32674427 | −1 | +1 | +1 |
| 32676894 | 32676866 | 32676871 | +1 | −1 | −1 |
| 32676938 | 32676982 | 32676977 | −1 | +1 | +1 |
| 33360896 | 33360898 | 33360921 | −1 | +1 | +1 |
| 33360904 | 33360944 | 33360951 | +1 | −1 | −1 |

## 2a · What X reads before and after the meeting

Each of the ten stations starts with one resident. Elsewhere the
opening is empty. The grants and ready doors are supplied. Let
\(s=2q_W=q_X\) modulo three. X receives from U and Y before its first
issue. Its first three tasks on disposable copies cost 0, 0 and 1
additional grants. Each receipt adds \(s\) to X and subtracts it from
the payer. U has already paid W the opposite price and so clears its
account. W's return cancels its opening increment. X reads \(2s=-s\)
and Y reads \(-s\). The [reader](verify.py) checks this from the
matched tickets and separately from prices against the cold opening.

* Withhold N's resident. One payment stops there. X can now pay once
  and holds the **entire** sign. Withhold A's instead and U retains a
  change as well.
* Release the second grant only after the first settles. X records
  receipt, issue, receipt, issue. The total on every directed edge and
  the final prices agree with the joint launch. The order distinguishes
  them.
* Let X pay onward. One payment stops at its first exit. The other
  goes through U and C to a different vacancy. All those payees have
  zero price on this meter. X and Y keep their changes through clearance.
  The sign therefore fails a test of continued transport with the pair.

[Asking after capture](ANSWERS.md) lets the two catchers recover
the launch sign on all six guides with 29 alternating grants and
no clock markers. A control traces the distinguishing response to
an earlier relay.

[Changing the meter](CONTINUATION.md) puts a sharper limit on this
test. The two final catchers have identical records for 40 of the 55
launches, including all three signs. Even allowing both lanes to carry
ternary prices, a reading that follows the pair to both exits can only
count the units at a common price on these paths.

## 2b · Who can tell what was launched?

Turning W to Z and funding U and V reproduces the joint launch's
closing holdings and ready doors. Only W, U and V have different
payment books. The [harder control](SOURCES.md) keeps even the
opening hands fixed. Admit two grants among the ten residents, with
repetition. The six guides and both receiving orders give 660 runs.

Among the 55 choices per run setting, X and Y's first two incoming
payers leave 3 or 16 possibilities for the W pair depending on priority.
Their total receipt and issue counts leave 15. Their entire books still
leave exactly three launches. These are W twice, U with Z and Z with C.
The latter two start neutral. In the U and Z control both paths take just
three payments to reach X. X gets the same two local credits.

**X and U identify the W pair.** X must first receive from U and Y,
in either order. U's first contact with W must be a receipt.
This rule separates the W pair in every tested setting. U is also
one contact from X. To distinguish the launch sign on *all* 55 choices,
two contacts around X suffice if W may report. W and X can each count
their issues minus receipts since each starts and finishes with one
resident and only these two launch sites have a stock price.

**With W silent, three contacts are necessary and sufficient for all
launch signs.** W with Z and Z twice agree everywhere within two
contacts of X except at W. Z is three contacts away. Use these readings
on the tested slate.

1. If Z received from W, count two grants at W.
2. Otherwise count one if U first received from W before paying W and
   Z never paid W. In every other case count zero.
3. Multiply by W's stock price. Add X's own net issues times its stock
   price and reduce modulo three.

The [enumeration](sources.py) compares every possible panel that
includes X and excludes W. X, U and Z are the only smallest panel
for the sign. Using only totals of receipts and issues requires V as
well. The rules were extracted from the finite table. Other launch
sites, delays and unknown vacancies fall outside it. All comparisons
use local credits and named payments. None measures proper time.

## Reproduction

[Price trials](books.json.gz) · [Fixed openings](sources.json.gz) ·
[Native acquisition](collect.py) · [Guide search](guides.py)

Run `python -IBS verify.py`, `python -IBS sources.py` and `python -IBS bound.py`
here. Run `python -IB collect.py` with NumPy and a C compiler to
repeat ordinary service and the held price probes. The physical contact
map includes all guide stations and the working neighbours of the
reporters. Both four and seven extra layers reproduce the same entries.
No exterior station can pay without first receiving. Each issue has
a matching receipt at the physical address. This is a finite experiment
with an empty exterior, distinct from a survey of ordinary sphere traffic.
