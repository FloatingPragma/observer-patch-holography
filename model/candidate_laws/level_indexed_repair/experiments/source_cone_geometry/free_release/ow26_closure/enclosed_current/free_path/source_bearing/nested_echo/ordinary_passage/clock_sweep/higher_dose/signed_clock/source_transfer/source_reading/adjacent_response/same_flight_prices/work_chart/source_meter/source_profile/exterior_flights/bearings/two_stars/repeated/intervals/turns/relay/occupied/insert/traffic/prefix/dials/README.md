# Which neighbour pays 180 first?

**2a and 2b · Level-indexed repair v0.1.** Observer 104 uses its
own receipt count and the last count it heard from 79. At its
thirtieth payment to 141 it can predict who pays 180 at credits
40 and 41 and whether 180 pays between them. The comparison works
for any finite additional purchases at 52 and 54 after the specified
opening. An [extra buyer](PROOF.md#what-one-more-buyer-changes) can
change the order while five journal prefixes stay identical.
A second receiver, 192, has two different answers even
when 104 reads the same complete record through that payment.

[Payment books](books.json.gz) · [Reader](read.py) · [Proof and controls](PROOF.md)
· [Native replay](acquire.py)

## What 104 reads

Use the [U51 preparation](../third_capture.py) on the bounded
3,226-home Level 202 patch with its absorbing boundary, seed 1477.
Register 104 with 79. The experimenter supplies the registration,
the q97 opening, the funding and the choice of contacts. Use the
original station numbers before the [registration](../../../acquire.py)
renumbers the two lanes of a home together.

At each of 104's payments 29 and 30 to 141 through door zero,
read 104's own clock and the latest credit of 79 reported to 104.
Let L count 104's receipts between the payments. Let P be the
advance of the reported count modulo three, so a full turn of
79's dial leaves P unchanged. Both differences survive independent
changes of clock origin.

| P | L | Credit 40 at 180 | Does 180 pay between? | Credit 41 | Prefixes |
|---|---|---|---|---|---:|
| 0 | 2 | 141 | Yes | 227 | 12 |
| 0 | 3 | 141 | Yes | 227 | 24 |
| 1 | 2 | 141 | No | 227 | 6 |
| 1 | 3 | 141 | No | 227 | 30 |
| 1 | 4 | 141 | No | 227 | 32 |
| 2 | 3 | 141 | No | 227 | 16 |
| 2 | 4 | 227 | Yes | 141 | 32 |

The payments in question are 141's 23rd and 227's eighth to 180.
When the two come in one visit, the receiving priority lists 141
first. An intervening payment separates two visits. Observer 141
receives 104's thirtieth payment before making its 22nd to 180.
That reaches 180 at credit 38 or 39. This chain puts the reading
at 104 before both targets. The prediction stays with 104 until
the observers compare journals.

With P alone the best rule misses 16 cases. Only at P = 2 does
L change the prediction. Even the full journal at 104 leaves
ties if we erase 79's reports. The distinction matters for clock
calibration. The [same earlier readings](PROOF.md#why-a-fixed-clock-transfer-fails)
at two senders can precede either a grouped arrival or a reversal
at their common receiver. A physical time scale would need a way
to separate changes of travel or waiting from changes of clock
rate. The final law remains open.

## Replay

From this directory run `python3 -IB read.py` for the stored
comparisons and integer bounds. Run `python3 -IB acquire.py` on
Linux with NumPy and a C compiler to repeat the native releases.
The reader checks the digest of the uncompressed archive. The
archive includes the opening for the proof, the grants, the
journal prefixes with full addresses and tickets, and a digest
of the settled payment tape for each representative. Identical
prefixes share one copy. Each preparation also includes the
three controls with the same budget at different stations.

Each of the short sources (3,3,0,0,0) and (4,0,1,0,1) uses both
early and late preparations. Each has the same 152 possible
sequences of outgoing counts through the target. Reversing the
worker order gives the same records. The counts in the table
describe one such set of possibilities. No sampling frequencies
or statistical independence enter the comparison.
