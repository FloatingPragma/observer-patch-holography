# Reconstructing the ticks when the rhythm changes

The [periodic signal](../pulses/README.md) lost its regularity on ordinary openings. Could exterior observers still recover the two outlet counts? On level-indexed repair v0.1 they bounded all 3,668 readings they could bracket, with at most five ticks between the limits. This comparison reconstructs counts using surrounding records, some later than the measured event. The [clock comparison](README.md) asks what those counts could mean for duration. The final law remains open.

[Plan](PLAN.md) · [Reader](clock.py) · [Full settlements](settle.py)

## 2a · Which ticks?

Whenever 408 receives from 387 and 397 together, look for a payment from 387 to 516 and one from 397 to 530 in their respective same dispatches. Each receiver counts payments from 541 through that intake. Match each payment by the directed contact and its ordinal. Scan 408's first 300 intakes. Withhold all eleven books on the path and its immediate neighbours, including both receivers. Give the readers the contact roster and stock four. The 79 exterior books use only contact order. A second calculation supplies the first paid side at each of the eleven hidden sites.

The full Level 3 openings use placement one, seeds 41113, 42049, 43517 and 44087, both priorities and five original marks. The first meeting in each opening lacks a bracket. All 1,834 other meetings give two readings. The scan omits a meeting only when an exterior side count lacks an earlier or later witness. Changing traversal preserves the native fingerprints.

## 1 · The count identity

Follow the path 275, 524, 537, 542, 541. Give those registers weights 1, 3, 8, 21, 55. Give a payment to the selected receiver from 541 weight 144, all other exits zero. These numbers solve three times the local weight equal to the sum of the three destination weights. Equivalently start with one beside collection and continue the recursion \(w_{j+1}=3w_j-w_{j-1}\), starting from zero outside.

At each register start a table at zero on door zero. Advance by its own weight less the destination weight at each door. The table returns to zero in three advances. An internal payment removes the sender weight from stock, adds the destination weight and advances the table. These changes sum to zero. A selected exit removes 144 in total. Add an incoming payment at the weight of the entry site. Thus

\[
144N=3\sum_u w_u+\sum_v w_{\mathrm{entry}(v)} F_v
     +H_{\rm start}-H_{\rm stop}-R .
\]

Here N counts selected exits, F counts inputs from the six neighbours, H sums the table entries at the hands and R counts weighted unspent units above one per site, including internal payments in flight. Stock four supplies the first term. The five table ranges have widths 2, 5, 13, 34 and 89. They sum to 143 at either outlet.

## 2b · Locating both ends of a count

With at least one resident, every intake forces an issue at the next visit. Consecutive receipts in a book therefore constitute one intake. Up to three issues immediately follow. Any remaining issues in that block come one visit later, since a register can hold at most six spendable units here. For a ticket sent after an intake, the receiving intake is one alternating service step later for the first three issues or three steps later for the rest. Omit the opening issues without an intake. Match tickets as in the [gap comparison](../../../../../../collective_current/two_remaining/GAPS.md). Add these signed differences along matched tickets in the exterior. Only relative order in the same connected set enters a bracket.

Take the issue by the odd payers that marks 408's intake as position z. Count the inputs through position z−1, before the simultaneous odd issues. Include the marked payments from 541 to the receivers, leaving any new internal payments to even sites in transit. Each of the six input suppliers pays two other exterior neighbours. At each of these twelve receivers bracket the last included ticket by the last aligned ticket at or before the cut and the first aligned ticket after it. Use position z−1 for payments from even suppliers and z−2 for those from odd ones. Unaligned tickets between those ordinals can fall on either side. The positions serve to match exchanges and carry no duration.

Each supplier cycles over three doors. Its payment count into the path differs from either exterior count by at most one. With a first paid side, each exterior count instead bounds the length of the cyclic word. For a door at position q in the first triple, counts between a and b put the word length between \(q+3(a-1)\) and \(q+3b-1\). Intersect both ranges and count the input door in the shortest and longest possible words.

The even sites emptied their opening reserve at first issue and receive at most three units per visit. At the cut neither holds a reserve. In flight at most two payments can be heading to each, with total weight at most \(2(3+21)=48\). For each odd site the initial three spendable units fall by one per missed incoming payment until exhausted. At the ith intake of 408 at least i odd visits have occurred, also at least each input count's lower limit. Let m be the largest of these bounds. At a site with k external suppliers the first m visits miss at least
\(km-\sum_v\min(m,F_v^{\rm upper})\)
of their payments. Subtract this from three and clip at zero for the remaining reserve. No odd reserve exceeds three, so their combined weight is at most 192.

With exact exterior side counts each uncalibrated F has width at most two. The input weights sum to 143. The numerator in the count identity spans at most \(2(143)+2(143)+48+192=812\). Division by 144 leaves at most five between integer limits. A known opening hand at a supplier can still leave one last unobserved payment, so the input term spans at most 143. Knowing all opening hands also fixes the initial table term. The width then falls to at most three. With zero odd reserve the two guarantees become four and two.

## 2a · Held-out readings

| Width in ticks | Hidden hands | First paid sides supplied |
|---|---:|---:|
| 0 | 0 | 266 |
| 1 | 0 | 1,734 |
| 2 | 328 | 1,292 |
| 3 | 1,672 | 376 |
| 4 | 896 | 0 |
| 5 | 772 | 0 |

All twelve brackets are exact for 2,540 readings. The reader checks the tighter limits whenever their premises hold. Every bracketed reading is inside its interval under both calibrations. A rule expecting one payment from 541 per three receiver credits, with any initial phase, fails on 1,980 readings. It needs the payment count to be the floor or ceiling of one third of the local credits.

For seed 41113 the first and last covered meetings are intakes 2 and 299 at 408. The two counts advance from 2 and 2 to 259 and 260. The local credits advance from 6 and 6 to 786 and 818. Across all openings the two count increments agree within one. This follows also from the common payer's rotation across any contiguous word. It supplies one shared source of ticks. Independent physical calibration remains open.

Run `python -IBS read.py` in this directory to check the readings and `python -IB settle.py` to reproduce the pinned archive with NumPy and a C compiler.
