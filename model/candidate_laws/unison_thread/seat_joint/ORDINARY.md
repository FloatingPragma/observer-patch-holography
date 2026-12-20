# The one-write comparison in three ordinary settlements

**Home 430 can infer a transfer between two other homes.** On L3-1513001
it ends write 4 with a single after meeting 418. On its own write 5
its middle partner is 418. Those two readings, given the contact
pattern below, predict that 418 received a unit from 1041 at their
last contact on 4. Their reports confirm word 12 at 418. This
is a retrospective check. The comparison spans one local modular
reference interval $\pi/(6\log 3)$ at 430. It gives no flight time.

[All comparisons](ordinary.json) · [Reader](ordinary.py) ·
[Independent checks](test_ordinary.py) · [Order proof](Remote.lean) ·
[Three delivered packets](../seat_stock/data/manifest.json)

## 1 · Which contacts occurred?

Read all three [unmodified L3 archives](../seat_stock/OBSERVED.md)
using the [verified loader](../seat_stock/observed.py).
Receivers 0 and 1279 sealed the same active reports within each run.
These are comparisons from those reports. We ran no new settlements.

Take a last-to-last contact. Each endpoint's preceding middle slot
must meet a distinct feeder in its last slot. Both of these feeder
comparisons must have the same odd incoming sum. Read those sums
from the outputs immediately preceding them. This fixes the test
before using the last contact word or any next appointment. The
pattern isolates the two feeder choices and the central comparison.
The candidate L2 example uses sum 1. Include its reflected version
with sum 3 and count the two separately.

| Ordinary run | Active writes | Sum 1 | Sum 3 | Eligible sides | Marks |
|---|---:|---:|---:|---:|---:|
| L3-1503001 | 272 | 20 | 19 | 12 | 0 |
| L3-1513001 | 4518 | 26 | 26 | 21 | 3 |
| L3-1663001 | 443 | 77 | 26 | 33 | 3 |

At the lower endpoint each sum has six possible terminal words
by [the split calculation](Native.lean). Here are their pooled
counts in the indicated order.

| Feeder sum | Words | Counts |
|---|---|---|
| 1 | 0, 40, 10, 12, 28, 30 | 33, 28, 20, 14, 13, 15 |
| 3 | 40, 80, 50, 52, 68, 70 | 17, 20, 8, 9, 10, 7 |

The first run lacks word 70 for sum 3. Every other list contains
all six possibilities. The numeric offers retained in these packets
belong to a different pattern requiring a reciprocal middle contact.
Here the feeder partner is already in its last slot. The terminal
winner remains unresolved for equal inputs. Coverage concerns
load words. No estimate of the eight joint probabilities, uniform
stock saturation, or independent sample errors follows from these
frequencies. The same history can supply repeated comparisons.

## 2a · Which question can the feeder answer?

For each side let $r$ denote the feeder and $h$ its endpoint.
Use the [L2 eligibility conditions](ADMISSION.md) with the
following explicit requirements for other homes. In the original
ballot at $r$, $h$ must occupy the middle slot. Both other
partners of $r$ must finish single. Require a next active write.
This last write exists for all 388 sides. The agreed records
establish eligibility. The detector uses just the feeder's end
load and whether its next middle partner is $h$.

Mark when that end load is single and the middle partner is $h$.
For sum 1 predict a gain of one at $h$ at the tested terminal
contact. For sum 3 predict a loss of one. The feeder's own
comparison gives the sum. Without a mark exclude that signed transfer.

To see why, a single left at $r$ puts a vacancy at $h$ before
the final comparison for sum 1, or a double there for sum 3.
When $r$ ends single its other two priority scores are zero. A
single left at $h$ preserves the middle position by stable sort.
A vacancy or double moves that position except at a zero score.
In the convention putting $h$ first on the middle edge, the
exceptional reading is $-1/2$ for a vacancy or $+1/2$ for a double.
Reverse the sign for the opposite address order. These are
probability-zero ties under fresh continuous closing errors.
The compact archives omit the numeric closing meters. The
[reverse scan](test_ordinary.py) checks the required distinction
directly against the actual next input loads on every admitted
single branch. [Lean](Remote.lean) proves the signed implications
and gives a tie counterexample.

## 2b · Comparison and controls

Of the 388 sides, 76 have the right middle ballot and 66 also
meet the other-partner test. The remote mark agrees with all 66
central readings, including three gains among 39 vacancy cases and
three losses among 27 double cases. Sixty mark absences agree.
Replacing the next appointment by the original ballot produces
22 false positives on the same 66 sides. Applying the detector
without the eligibility checks gives 39 errors across all 388 sides.

For a double example, home 164 on L3-1513001 ends write 17 single
and records 216 as middle partner on 18. On 17 the last word
at 216 is 68. It sent one unit to 240. Both examples test a
remote implication about the agreed history. They leave open
the interpretation of elapsed time as a range, a physical source
of gravity and transport of a persistent particle.

## Replay from the repository root

~~~sh
d=model/candidate_laws/unison_thread/seat_joint
python -m model.candidate_laws.unison_thread.seat_joint.ordinary | cmp - "$d/ordinary.json"
python -m pytest -q "$d/test_ordinary.py"
(cd Lean && lake env lean "../$d/Remote.lean")
~~~
