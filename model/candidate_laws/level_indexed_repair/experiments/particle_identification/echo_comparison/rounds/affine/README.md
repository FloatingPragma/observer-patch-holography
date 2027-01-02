# Can a different choice of clock make the transfers affine?

**2b · Level-indexed repair v0.1 · Complete Level 4, stock four.**
Allow a different rate and offset for each directed pair of readers.
Even then the first reports cannot all fit. The [reserved opening](PLAN.md)
gave **five** triples with both signs of the same comparison. One
would have sufficed. The final law remains open.

## A comparison using three books

Use the [same ten observers](../README.md). Take every rise in the
maximum reported at intake close. From the author's issue bearing
that exact credit to its first arrival in the receiving intake, test
a fixed increasing affine map between the two local dates. Allow
any strictly increasing dating of each observer's events. If several
payments could account for the rise, the test allows a choice within
these windows. A mark skipped by the closing maximum supplies no row.

Write F for going from A to B and back and G for going from A to C
and back. Both are compositions of the proposed maps. The difference

$$
 G(F(t))-F(G(t))
$$

is constant since the slopes of the two compositions are equal.

Compare four reports P on A B A C A with four Q on A C A B A.
For P each next issue is **before** the preceding arrival. For Q
each next issue is **after** it. P starts earlier but ends later.
Thus applying the maps consecutively to P's start must finish later
still, by monotonicity. Applying them to Q's start must finish
earlier than Q did. Hence $G(F(t))>F(G(t))$ at P's start. These are
bounds from separate reports. P is not a sequence of replies.
A second witness with B and C exchanged forces the opposite sign.

Here is the comparison at A = 0, B = 50 and C = 151 on seed 613427.
Each entry shows author credit at issue → receiver credit at close.
An issue from the receiving close follows the receipt. An issue
from a lower credit precedes that intake because no payment can
leave within an uninterrupted group of receipts.

| Order | First | Second | Third | Fourth |
|---|---|---|---|---|
| P via 50 first | 2523 → 2388 | 2385 → 2551 | 2549 → 1256 | 1255 → 2645 |
| Q via 151 first | 2529 → 1249 | 1249 → 2611 | 2611 → 2447 | 2449 → 2642 |
| P via 151 first | 2495 → 1241 | 1240 → 2591 | 2588 → 2432 | 2430 → 2614 |
| Q via 50 first | 2498 → 2370 | 2370 → 2529 | 2529 → 1249 | 1249 → 2611 |

The two Q rows share two reports. The [reader](read.py) checks all
14 distinct reports on the raw columns, including the earliest
possible arrival in each intake.

## What two books alone can do

For just one pair of readers these first reports always admit
translations if the only restrictions are the two local orders and
the matched first reports. Start with any increasing auxiliary dates
respecting causality. In each direction the selected issues and the
corresponding receipts increase strictly. Interpolate the pairs of
dates linearly with slope one on the tails. This gives increasing
bijections $f,g$ of the real line above the identity.

Set $H=g\circ f$. Map $[x,H(x)]$ increasingly onto $[0,2]$ and
extend by $h(H(t))=h(t)+2$. The iterates cover the line since a
finite limit would be a fixed point. Use $h$ for the first book and
$h\circ f^{-1}+1$ for the second. Both transfers now add one. Other
reports, further observers or bounds on clock drift impose additional
requirements.

## How large is a miss?

In a proposed dating let $e_i$ be the gap between the starts and
$d_i$ the gap between the finishes at A for witness $i$. Use the
product $s$ of all four slopes. Allow each four-leg chain an error
budget $\eta$ in A's units, adding the absolute leg errors multiplied
by the slopes of the subsequent legs. The two orientations require

$$
 4\eta\ \ge\ d_1+d_2+s(e_1+e_2).
$$

Indeed each comparison loses at most $2\eta$ and adding cancels
the constant difference. No numerical lower bound in seconds follows.

## Reproduce the comparison

| Hand seed | Directed reports | Witnesses | Orientations | Both signs out of 360 |
|---|---:|---:|---:|---:|
| [1477](../1477.json.gz) | 69,541 | 38 | 30 | 3 |
| [20270131](../20270131.json.gz) | 69,765 | 48 | 44 | 6 |
| [Reserved 613427](613427.json.gz) | 69,786 | 45 | 33 | 5 |

Run **python3 -IBS read.py** here. Run **python3 -IB acquire.py**
with NumPy and a C11 compiler for the [fresh replay](acquire.py).
Both priorities give identical closing columns and different tapes.
The decompressed archive has SHA-256
`ba1598ada944fa82ad262f00de972b46268f0e984be00d058052dfa82b676fc2`.

As in the [original replay](../acquire.py), the 0 and 7 reports are
checked against native counters. The others come from matching paid
books after settlement. Individual links with variable relay waits
remain possible. A different test [selects prompt returns](../prompt/README.md)
before using them as ticks.
