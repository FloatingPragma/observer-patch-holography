# Counting handoffs from a marked purchase

**2a and 2b · bounded Level 202 · q97 · seed 1477.** On 216 sets of signed books the observers can construct one candidate calibration of all 807,351 local intervals between successive retained intake closes. Each observer uses its issue run and a single integer forwarded with each payment. No one has to solve for the other observers’ dates or fit contact prices. **Identifying these counts with physical durations remains an open premise.**

[Further funding and the one-bit distinction at 233](ADD.md)

## Two passive readers

Use the [purchase after 18’s receipt 57](../../../CLOCK.md#what-was-measured). Start each local book at its marked boundary. Match issues and receipts by directed contact and ordinal. Include issues to the collector when counting issues. No reply comes from the collector.

* **Longest handoff chain $H$.** Begin at zero. Forward the current value on issue. On receipt of $h$ write $\max(H,h+1)$. Induction on the matched order gives the maximum number of payment arrows on a path ending here. Local order links cost zero.
* **Count with service capacity $D$.** Begin at zero. Before each fourth, seventh, tenth and subsequent such consecutive issue, increase $D$ by two. Send the current value on every issue. On receipt of $d$ set $D=d+1$ and start a fresh issue run. The first three issues after a receipt carry its value. The reader can keep a flag for a fresh run and the position modulo three.

These are computations on shared notebooks. An online instrument would need a purchase marker and a field carrying the count. The archived payments did not deliver this extra field. A receiver need only recognize its first local entry of the purchase, with no simultaneous clock reset. It can identify an intake close retrospectively at the next issue or once the book is complete. The [memory bounds at 186](../README.md) concern a different instrument using snapshots of delivered credit numbers.

## Why the correction works

Use the [alternating service rule](../../../../../../../SPEC.md#opening-and-service), a settled opening and a single purchase with no further funding. Impose one boundary condition. Every working book beginning with an issue must begin at the first active lane’s initial service. On these records precisely 5, 25, 27, 29, 31 and 71 start with issues. All twelve buyers receive at least six units each. Every funded buyer on the initially active lane must pay immediately. The six leading books are exactly the odd buyers. There are no other leading issues, so the boundary condition follows. Changing the launch can invalidate this condition.

For the proof only, number alternating service opportunities from zero. Inductively an issue at opportunity $k$ carries $D=k$ and its delivery writes $k+1$.

1. The leading issues have the asserted value by the boundary condition. A receipt can only come from the opposite lane, so the incoming tag plus one names the receiver’s next opportunity.
2. If the latest receipt is followed by an issue, the worker must pay at that next opportunity. Otherwise it lacked a surplus and could only acquire one through an intervening receipt. The first up to three issues use that opportunity.
3. A fourth issue without another receipt requires stock left over after three payments. The next opportunity for that worker comes exactly two later and it must pay then. Repeat for every additional group of three. This argument also applies to the leading run.

Discard the first receipt at an initially vacant worker from the timing comparison. Thereafter any receipt gives a surplus. Consecutive retained receipts must therefore belong to the same intake, since a later intake requires an intervening payment. The last receipt in the run is the close. Match the first up to three payments after each retained close to their receiving closes wherever both qualify, as in the [expanded comparison](../../fork/PROOF.md). For every such arrow $a\to b$ we obtain

$$D(b)-D(a)=1.$$

Successive retained closes in a local book strictly increase. To extend this solution to strict dates for all entries, break each local run of equal labels in book order with offsets of magnitude below $1/4$, keeping its at most one retained close fixed. Every matched payment still advances and all selected close differences remain one.

This constructs the equal-delay solution from local dependencies. It also explains the danger of reading a single master clock into it. **The labels reconstruct a service index.** The proof uses that index to check the counter. An observer has no independent duration measurement just by recovering it. Neither a common physical origin nor a universal rate follows. In particular, load-dependent delays or other compatible local rates could change the duration prediction.

## What the books decide

Run `python3 -IBS check.py` in this directory with Python 3.10 or newer. The [stdlib replay](check.py) reads the [five purchases](../README.md) at both priorities of 27, [all 66 pairs on each of A, B and C](../../../pulse/NEXT.md) and [eight reversals at 79](../../../pulse/README.md). These are comparisons after disclosure. The counts below cover payments to working readers.

| Books | Payments | Selected arrows | Retained closes | Local gaps | $H$ jumps by three across payment | $H$ ties after issue |
|---|---:|---:|---:|---:|---:|---:|
| Five twice | 49,514 | 48,534 | 38,220 | 36,150 | 0 | 4 |
| 198 pairs | 1,012,258 | 992,602 | 782,536 | 741,280 | 18 | 63 |
| Eight reversals | 40,836 | 40,040 | 31,587 | 29,921 | 1 | 4 |

**Both counters agree at every retained close.** This agreement is checked on the sample. The simpler counter can miss a service inside a run. Thirteen jumps occur on the fourth issue from 12 to 25 and six on the fifth from 14 to 5. On C with extras at 12 and 29, post-purchase entry 151 of 12 pays entry 119 of 25. The two $H$ readings are 51 and 54. The $D$ readings are 53 and 54. A tie in the last column means the first receipt immediately following an issue has the same $H$ as that issue. The corrected counter strictly advances in every such comparison.

On A, B and A with one extra at 0, 5 or 14, in that order, write $[i,j]_u=D(u,j)-D(u,i)$ at local lifetime receipts. At 233 count receipts from the purchase boundary. Both priorities give

* $[4,5]_{186}/[7,8]_{186}=5$ and all thirteen [comparison dates](../README.md) from credit 3 to 15, relative to the first in units of half the reference interval.
* $[28,29]_{110}/[21,22]_{110}=39,36,27,28,31$ respectively. The value 36 selects one point inside the open band for B.
* On A and B, $[3,4]_{233}/[3,5]_{233}=12/20=3/5$. This is a choice on the original records, agreeing with the [inference from a later grant](../../fork/README.md) under its delay assumptions.

**Control without the purchase marker.** Start $H$ at the beginning of the full archived histories of the five trials under both priorities. The result still agrees up to a separate origin at 186 and 233 in each book. At 110 it needs two different offsets within each book. Exactly 59 selected arrows per trial lose the unit difference and 80 local gaps change, rising to 91 on B. Thus a check confined to 186 and 233 misses the dependence on the chosen preparation boundary.

A discriminating physical test would measure the two intervals independently at 110 on B. A ratio inside the earlier open band but distinct from 36 beyond errors would retain the earlier comparison while excluding a duration proportional to this count there.
