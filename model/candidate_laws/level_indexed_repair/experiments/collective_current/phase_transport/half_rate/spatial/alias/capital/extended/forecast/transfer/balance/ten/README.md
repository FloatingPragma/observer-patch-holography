# Two jobs disagree on the blank

**2a · OW-03 and OW-30.** At P1 and P2 the blank costs **6 + 6 = 12**
grants for the short job. The calibration from the eight first/opposite
launches predicts **10**. The same long bill of 68 grants accompanies
every short total from 8 through 12. No function of the long total
alone recovers the short one.

[Forecast and prior knowledge](PLAN.md) · [Native records](ten.json.gz) ·
[Acquisition](acquire.py) · [Independent checks](read.py)

## Match the appointments

On bounded Level 202 observer 65180 receives its first and second
payments from 65157. At each intake closure on a separate copy, request
two payments each at 65163 and 65155, then three each at 65252 and 65176.
As in the [original purchase](../../../../../../suppliers/README.md),
suspend ordinary service and give one grant on refusal, retrying at once.
The complete Level 5 mounting uses the corresponding four workers. Call
the sum across appointments W. Sum the [32-payment bills](../../../PLAN.md)
on both arms over both appointments to obtain T. Each order uses a fresh
copy. These totals compare preparations across repeated trials.

All 512 new purchases, covering 64 launches at two stops on both
mountings and scans, use the same 52 book prefixes as the longer jobs.
All 32 overlaps with the original bounded purchases match in bids and
signed entries. Every untouched continuation agrees through clearance.
Counts below give settings per mounting and scan. All four tables agree.

| T | W = 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|
| 66 | 9 | 6 | 1 | 0 | 0 |
| 67 | 12 | 10 | 8 | 2 | 0 |
| 68 | 4 | 4 | 5 | 2 | 1 |

On the eight f/o settings, with h neighbouring disagreements, the totals
are $66+h$ and $8+h$. If each total measures the same scalar energy of
the preparation with its own fixed nonzero affine conversion, those
calibrations require $W=T-58$. **40 of 64 settings fail.** Even the
blank `---` and the double launch everywhere `bbb` tie at T = 68 and
give W = 12 and 8 respectively.

## What the additional reading supplies

For one arm at one appointment let x indicate a companion payment at the
near reader's primary intake. Let y be the far supplier's spendable
amount less one in the longer job. Its measured bill is $17-xy$.
In the short job the corresponding supplier starts with no spendable
credit. Its two issues cost two grants and pay its buyer y times.
The buyer starts with $3-x$ spendable and must pay three times. Neither
pair can pay the other. Hence the short contribution is $2+x(1-y)$.
Subtracting gives $-15+x$.

Across both arms and both stops the exact identity is **W = T − 60 + N**.
N counts companion receipts at P1 and P2 on the first and middle
readers, 65266 and 65180 on the patch. Both always contribute one on f/o.
This correction uses a separate observation. It explains how the order
changes the purchased work and leaves identifying an excitation energy
open.

Run `python3 -IBS read.py` here. In the native environment use
`python3 -IB acquire.py` to reproduce and compare the uncompressed archive.
