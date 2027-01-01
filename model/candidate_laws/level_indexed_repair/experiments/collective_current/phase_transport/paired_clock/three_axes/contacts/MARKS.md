# Can each reader recover the other clock's marks?

**Level-indexed repair v0.1.** With six incoming marks for
calibration, the readers predicted every mark from receipt
7 through 24 in both initial panels. After that the same rule
breaks on the complete sphere. Following a particular payer
helps. The remaining errors measure changes in the sender's
balance of receipts and issues on these records. This is a
count comparison. Proper time and the final law remain open.

## 2a · Predicting withheld reports

The [plan](PLAN.md) distinguishes three comparisons. Use the
[same 18 priority settings](README.md) per level. In the first,
B keeps its incoming C marks and all 82 other payment books
outside C, S and R keep their operation labels. A proposed
C–R registration failed before any measurement. The engine
requires an odd second register and both are even. Instead
use two separate matches, C–S and R–S. The 85 retained payment
books agree exactly with the C–B run in each setting. These
are replicas, not three simultaneous registered reports.

The first positive report of the other reader's credit gives
the following local readings. The letters c, s and r refer
to the positions in the [payment loop](README.md).

| Reader | Peer | First positive at local credit | Mark |
| --- | --- | ---: | ---: |
| C | S | c | 1 |
| S | C | s − 1 | 3 |
| R | S | r − 3 | 3 |
| S | R | 4 | 3 |

C and R together determine nine pairs of positions. S's
first report from C separates the two remaining choices in
each pair. S's payment book and both of its incoming streams
taken across the two runs distinguish just the two s values.
Pooling the three readers' observations identifies which of
the eighteen paths to use in the energy inequality.

Take the first positive position k and its mark m from the
first six receipts. Predict \(m+3\lfloor(i-k)/3\rfloor\)
at receipt i. A control adds one to the sixth mark for each
new receipt. After inspecting the errors beyond 24 we added
a second rule. Remember the payer at k. Starting at the
sixth mark, add three only on receiving from that payer.
This second rule sees the current payer while the mark is
withheld. The other rules need only the receipt count.

## Results

Numbers count correct predictions across four streams per
setting. They are exact counts with shared preparations.
Only the later orientations test the payer rule prospectively.

| Panel | Credits | Scored | Unit advance | Every third | Payer |
| --- | --- | ---: | ---: | ---: | ---: |
| Original Level 5 | 7–24 | 1,296 | 432 | 1,296 | 1,296 |
| Original bounded 202 | 7–24 | 1,296 | 432 | 1,296 | 1,296 |
| Original Level 5 | remaining | 252 | 72 | 228 | 252 |
| Original bounded 202 | remaining | 306 | 90 | 306 | 306 |
| Other orientations, Level 5 | 7–24 | 288 | 96 | 288 | 288 |
| Other orientations, bounded 202 | 7–24 | 288 | 96 | 288 | 288 |
| Other orientations, Level 5 | remaining | 332 | 99 | 158 | 236 |
| Other orientations, bounded 202 | remaining | 68 | 20 | 68 | 68 |

The later panels use both extreme orderings (1,3,4) and
(3,4,6). The Level 5 cut extends further than the original.

| Level and orientation | S | C | R |
| --- | ---: | ---: | ---: |
| 5, 0 | 1933 | 1934 | 1746 |
| 5, 2 | 2031 | 2026 | 2024 |
| 202, 0 | 64155 | 64158 | 64148 |
| 202, 2 | 64775 | 64772 | 64770 |

## 2b · Opening the sender's book after scoring

On Level 5, orientation zero, setting (1,3,4), S reads 27
at receipt 26 from C. The next payment from C comes at S's
receipt 28. The payer rule predicts 30 and S reads 29. C
issued three times between these dispatches and received only
twice. This is the first credit index at which the payer
forecast fails.

For each matched issue write b for the sender's cumulative
receipts minus cumulative issues, counting that issue.
On the same door the issue count increases by exactly three
per payment. The credit change between direct payments j and
k is therefore

$$
 \Delta M=3(k-j)+b_k-b_j.
$$

Here M is the sender's credit at issue. On a direct receipt
the [alternating service argument](../../../../two_remaining/PAIR_TIME.md)
identifies that credit with the reported mark. Conversely
a recipient can recover the change of balance from two direct
reports and their ordinals. No initial stock value enters.

At intervening receipts, later information might have arrived
indirectly. The [audit](cross.py) checks separately that the
latest direct issue accounts for every retained mark here.
It opens the sender's book, matches the outgoing door and
ordinal and checks every balance residual. All 96 misses on
the longer trials equal the balance change since the reference
issue at the sixth reading. That accounting uses the sender's
book after scoring. It is not a forecast of the next payment,
an energy change or a gravitational rate shift.

## Reproduction

Run `python -IBS cross.py` here. For acquisition use the law's
Python environment and native compiler. Run `python -IB acquire.py`
once without flags, once with `--cross` and once with `--transfer`.
The original [capture](../../circuit_run.py) verifies the retained
prefix after settlement and compares the registered journals.
The wrapper checks both traversals on complete Level 5 and
both collar widths with reversed traversal on bounded 202.
A patch does not establish a result for the full Level 202 sphere.

SHA-256 of each decompressed archive follows.

* [C–B](contacts.json.gz) `447ba18750f7547bd2ed6241546778b124658dd8959f5b2233d752bf34938b30`
* [C–S and R–S](cross.json.gz) `a7d3fa5a9d53af691bc980d918b593cdf1d2c068c98be9c5a2007bf55aa82cfd`
* [Other orientations](transfer.json.gz) `0bbcdf0e754b4501badf4e85c3c0c0f9b0402720babed7c431dc1bbfa026b39e`
