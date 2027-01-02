# Can two local clocks agree with the order of their own receipts?

**2a and 2b · level-indexed repair v0.1.** On a complete Level 4
sphere even observers who pool **every book out to two contacts**
can miss which of them receives a fourth payment first. In the two
cases below the same local clocks would have to give opposite
answers about the fraction of an interval already spent. This
excludes a stationary comparison based on those books alone.
The final law remains open.

[Plan](LOCAL_PLAN.md) · [Native books](local.json.gz) ·
[Acquisition](acquire_local.py) · [Independent replay](local.py)

## One pulse and no intervening purchase

Use placement zero and seed 1477. Start with one unit at each
working register. After settlement fund one more unit at a single
station. Only one payment can continue the pulse at each step.
Follow the actual issues and receipts through collection. Each
payment matches by contact and ordinal, and at the receiver its
receipt precedes the next issue. These records establish a strict
order without a date for the grant or a duration per payment.

On the complete Level 4 sphere compare A at 5357 and B at 5521.
Give the unit to 5181 on X and 5541 on Y. Number the payments
starting at one. Read each row on its own copy.

| Copy | A receives on payments | B receives on payments |
|---|---|---|
| X | 98, 102, 278, 494, 510, 962 | 148, 206, 228, 738, 888, 910 |
| Y | 146, 150, 172, 690, 706, 796 | 38, 120, 212, 394, 650, 836 |

At A the six incoming names are 5358, 5368 and 5290 twice.
At B they are 5616, 5160 and 5526 twice. Include both lanes at
each home within two contacts of either observer. All **208 postings
at the 40 registers taken together** match between X and Y, including
the masks. No station in this set receives a grant. Neither pulse
visits a source label or either designated reader, so no page or
carried reader count distinguishes the copies. This comparison
includes even the books completed after the events. It excludes
outside reports, including the grant location. The whole chain
is available separately to check the prediction.

[Another experiment](../../openRSI/thermal/shells/REVERSALS.md)
on the bounded Level 202 patch exchanges two routes between
episodes. Here each comparison is **within one pulse**, and the
clocks being tested time their own receipts. No rate or origin
has to carry from one episode to another.

## What must an independent clock show?

Start at receipt one, read again at three, stop at four. Let $f$
be the first interval divided by the whole. Require that within
each pulse the two local scales admit positive affine conversions
respecting the strict paths. All gains and origins may change
between copies. These conversions compare just the marked receipts.

On X the first A interval surrounds the first B interval.
The final A interval lies inside the final B interval. Hence
$f_A>f_B$. On Y the reverse containments give $f_A<f_B$.
Changing any origin or constant gain leaves each fraction fixed.

Thus even a joint deterministic rule with unlimited memory on
the specified books fails. A random reader with identical input
distributions also cannot predict the sign with success above
one half on equally weighted X and Y. More generally, if its two
error probabilities are $e_X,e_Y$, its input distributions must
differ in total variation by at least $1-e_X-e_Y$. Apply the
definition to the probability of reporting $f_A>f_B$, counting
a tie as a miss. This test permits a clock to learn something
else through an independent physical interaction.

The same three reversals occurred on the other two
[planned preparations](LOCAL_PLAN.md). On the complete Level 3
sphere the 16 registers within one contact shared 94 matching
postings. On the bounded Level 202 patch the two homes themselves
shared 22 matching postings across four registers. There A uses
receipts one, **two** and three, B uses one, three and four.
The claims are separate and use no conversion between levels.

## How much variation can a clock hide?

On Level 4 use all six receipts at each observer. Call the five
positive local durations $a_i,b_i$ in order. These could be
unwrapped transition angles from the [independent scan](../../openRSI/thermal/shells/TURN_SCAN.md)
with a stable frequency at each station during the pulse.
The frequencies can differ between observers and between copies.
The calibration, control of disturbances and angles remain open.

Allow **each gap** its own conversion factor to comparison units.
Let $D$ be the product of the largest-to-smallest factor ratios at
the two stations on that pulse. On X the second gap at A encloses
the first two at B, and the third at B encloses gaps three and
four at A. Multiplying the two strict inequalities and bounding
each ratio of conversion factors gives

$$
D_X\,a_2 b_3 > (b_1+b_2)(a_3+a_4).
$$

The fifth gap at A encloses gaps four and five at B. Thus
the same bound holds with $a_5$ replacing $a_2$ and $b_4+b_5$
replacing $b_1+b_2$. On Y exchange A and B in both tests.
For a stationary comparison
$D_X=1$. The other five angles then predict a lower bound for
the withheld $a_2$ on X. With errors take lower limits in the
two sums and upper limits for $b_3$ and the allowed $D_X$.
An upper limit on $a_2$ at or below that bound rejects the comparison
or its apparatus premises.

If each squared angle is within relative error $e<1$ of one
fixed positive value per station on that pulse, then

$$
D > 4(1-e)/(1+e).
$$

Equal local gaps require $D>4$ on **each** copy. With stationary
conversion even 60% error does not suffice. The endpoints are
sharp for the twelve receipts alone. In comparison units put a
gap of one between consecutive receipts at the same station in
the joint order and $\delta>0$ whenever the station changes.
The local gaps in these units are either one or $2+2\delta$.
For equal local ticks this gives $D=(2+2\delta)^2$. For stationary
conversion take those comparison gaps as the local durations.
Their squared values about the midpoint of the two extremes have
relative error tending to $3/5$ as $\delta$ decreases to zero.
Other postings can be inserted in strict order in the open gaps.
These dates demonstrate feasibility. They are not measurements.

## What a third observer predicts and where it fails

The door recurrence selected the three pairs in the plan.
The native service tested all 10,200 single grants on Level 4.
Both traversal orders and both receipt priorities reproduced
the selected cases and every retained match. The replay checks
coverage independently by following the opening doors.

**Completed books.** Exactly 28 grants give the same records
in the two-contact region. The first payer at 5530, three contacts
from B, distinguishes the following joint orders. Each letter
is a receipt at its named observer.

| First payer | Grants | Joint order |
|---|---:|---|
| 5535 | 4 | `AABBBAAABBBA` |
| 5515 | 24 | `BBAAABBBAAAB` |

One bit is necessary and sufficient on that class for an exact
choice between the two orders. The bit already exists as a
distinction at 5530. Further delivery would need a channel.
Selection by **completed** books uses later data.

**Earlier readings only.** Instead require just the first three
incoming names at each observer as above. These 155 grants include
the 28. Where fourth receipts exist, both triples and the first
report at 5530 precede both fourth receipts on the chain.

| First payer at 5530 | A fourth first | B fourth first | Neither fourth |
|---|---:|---:|---:|
| 5535 | 31 | 0 | 13 |
| 5515 | 20 | 54 | 35 |
| 5525 | 0 | 2 | 0 |

The proposed two-way report makes **20 errors**, leaves two
directions unassigned and cannot assume either fourth receipt
will occur. A different comparison found after inspection works
on these records. In all 107 cases with both fourth receipts,
the earlier station at the first pair is earlier again at the
fourth pair, with the opposite order at the third. This uses
a comparison of the earlier paths. It is not a forecast of the
existence of a fourth pair or an independent validation of a new
rule.

All 155 joint orders are prefixes of one of two repeating
words. The first six letters are either `AABBBA` or `BBAAAB`.
Repeat that block up to the number of receipts actually received.
This describes the observed order on the panel only.

A [follow-up with a native label](LABELS.md) brings the earlier
distinction to A on its very first receipt.

Run `python -IBS local.py` here. With the native service repeat
`python -IB acquire_local.py`. The decompressed SHA-256 is
`0281d0d1a4e3525c5f523d652af1c772c9a26e920cd59b6f39e48ae5b20af486`.
