# Can two complete journals serve as clocks?

**Level-Indexed Repair v0.1.** At two stations every local entry
agrees between two settlements. Yet the first two ticks at A must
have a larger ratio than B's in one and a smaller ratio in the other
if the clocks run steadily in common dates. Even letting each
station change its unit between runs fails. The
[three-reader calculation](MOTION.md) gives a separate test for
proper durations and a prediction for a motion detector.
The final law remains open.

On the [complete Level 0 sphere](common_source/README.md), the last
two receipt slots suffice to count turns while a neighbour pays on
every turn. Observer 3 also predicts net spending at two other stations
and distinguishes two distant buyers with identical receipt totals.
The comparison loses its guarantee when the supply thins.

## 1 · What the payments establish

Use the complete Level 1 sphere with one resident per working register
and one extra unit at 1. A is 13 (home 6, lane 1) and B is 50 (home
25, lane 0). Each receipt funds the next payment until collection.
At each step match sender, door, ordinal and payload at both ends.
The entire route is a comparison of the working registers' journals.
A and B alone do not know it.

| Preparation | A receives at positions | B receives at positions | Order |
|---|---|---|---|
| Placement 1, seed 942 | 84, 130, 132 | 113, 123, 135 | ABBAAB |
| Placement 1, seed 3508 | 206, 216, 226 | 119, 221, 223 | BAABBA |
| Placement 537, fifth source muted, switches 0,0 | 178, 188, 220 | 139, 207, 217 | BAABBA |
| Same, switches 2,2 | 54, 176, 178 | 157, 167, 181 | ABBAAB |

These are positions on the chain of matched payments. They give no
duration. The first pair was found by searching opening hands. For
the second pair, fix the hands in [the acquisition](acquire.py) and
change only the starting hands at 2 and 33. At each endpoint the
two journals within each pair agree in full, from opening through
the third issue, including payer tickets and labels. A receives from
2, 48, 14 and B from 89, 11, 55. Each payment reaching the endpoints
carries mask 18 in the first pair and 2 in the second.

## 2b · Four enclosures rule out a steady conversion

Allow any deterministic rule using both complete endpoint journals
together, even with hindsight. Give A's consecutive receipt intervals
positive readings X₁, X₂ and B's Y₁, Y₂. Both settings of a pair give
the same four readings. Consider any common dates respecting strict
causal order, with a separate offset and a positive scale a or b at
each station. Allow all four parameters to change between settings.

* ABBAAB forces aX₁ > bY₁ and bY₂ > aX₂. Multiplication gives
  X₁Y₂ > X₂Y₁.
* BAABBA forces bY₁ > aX₁ and aX₂ > bY₂. It gives X₁Y₂ < X₂Y₁.

The same argument works from each issue to its next receipt. The
enclosed visits fit entirely inside the outer absence, including
any handling. Neither a shared origin nor simultaneous issues enter.

This excludes a fixed conversion over the two intervals in each run.
Allowing a rate change between them fits either order, for example by
mapping the successive readings to their positions in the six-letter
list. The positions themselves have no claim to be time. Proper
durations need no affine conversion in general. The same contradiction
does apply to proper clocks if every enclosing segment maximizes
proper duration and each enclosure has a strict margin. Following the
incoming path, the inner clock and the outgoing path proves the
required inequality in that case. Accelerated observers can evade it.

## 2a · What the first payment tells A

At placement 537 the fifth label starts at B. Enable it without
changing the hands. On the first receipt A reads payer 2 and mask 18
for 0,0, payer 2 and mask 2 for 2,2. B's two books still agree.
One bit separates the two preparations. In any such single chain
B has to receive before it can pay. Once it pays, every later
transfer carries its label. Thus at A's first receipt bit 16 answers
exactly whether B already received a payment.

We [fixed a forecast](PLAN.md) for all nine switch settings and
challenged it by changing one more starting hand. Count each setting
once. These settings share a preparation and supply no independent
sampling error model.

| First payer, mask | Predicted order | Correct | Wrong |
|---|---|---:|---:|
| 2, 18 | BAABBA | 289 | 30 |
| 48, 18 | BBAAAB | 577 | 5 |
| 2, 0 | ABABABA | 560 | 61 |
| 2, 2 | ABBAAB | 1,072 | 93 |

All nine initial forecasts agreed. On **2,754** further settings,
2,498 agreed and 189 failed. There were 31 other inputs and 36 cases
without an A receipt. Bit 16 correctly answered the earlier question
in **all 2,718** with an A reading.

One miss rules out even a much richer forecast. With switches 0,0,
advance hand 0 by one step or hand 40 by two. With the label enabled
the whole endpoint journals again agree between these settings. The
orders are BAABBA and BABAAB. The second A and B receipts exchange
places. No computation on the two books can settle even that one
comparison in both cases. We retained both full sets of records
after scoring. Both settings remain in the totals.

## 2b · A smaller record of shared order

Install the two existing monitors on B and A in a separate replay
by renumbering whole homes. Keep physical names, lanes, priorities,
collectors, stocks and hands. The kernel requires the even endpoint B
in slot 0. Reverse worker traversal. Every payment word at every
working register matched in each replay. The new reports are extra
apparatus. The comparison below needs access to both sets of reports.

The monitor carries the greatest credit number known from each reader.
Independently, [the ticket reader](read.py) follows local journal
order and matched deliveries. At a join it takes the greater count
for each reader, then counts that reader's own receipt if applicable.
Induction in this partial order gives exactly the peer receipts in
the causal past. This checks the monitor without using its fields.

If receipt i at A reports j at B, the earliest possible joint rank
is i+j. Let h be the number of B receipts before the first one
reporting at least i, or all B receipts if none does. The latest
rank is i+h. Exactly j are forced earlier and all after h are forced
later. The others form a single ordered list incomparable with this
receipt. Put any prefix of that list before it and the rest after.
These choices extend to the full ticket order since all paths between
the two chains have already been included. This describes compatible
orders of the reports. A scheduler could select a particular order.

With one spare every rank is fixed. For the **16,552** receipts in
the new settings, even retaining one bit per monitored receipt after
comparison with the previous report suffices. Record whether the
peer count rose from its preceding value, initially zero. The first
reader starts with a zero. Each one begins a new run by that reader
and each subsequent zero continues it. Comparing the two lists
therefore recovers the whole order. This compression still requires
the counts at acquisition. It gives no elapsed time.

With two spares 25 of the 306 openings leave some order unresolved.
Of 2,976 cross pairs, 67 are incomparable. The earliest ranks still
agree with the reports at all 1,910 receipts. In ten settings the
first two readers' initial receipts are incomparable. An absent
label at A can now mean that B's news has yet to reach A.

Compression also loses information. With switches 2,2 put the extra
unit at 12 or at 46. A reports four zeros in both. B reports 1,1,4
or 2,2,3. Identical flags and the same first A input leave different
earliest ranks. Keep both counts when distinct payments can travel.

## Replay

From this directory run `python read.py` for the portable comparison
and `python acquire.py` with the native engine to settle every opening
again. The [archive](records.json.gz) has full journals for the six
base runs and the two examples selected after scoring. It also has
the six reversed-priority controls, the nine settings and all further
first readings and monitored counts. The six controls reproduced the
first readings and counts. The held settlement digests enter SHA-256
in the order specified by the acquisition, one binary digest per run.

* Uncompressed JSON SHA-256 `7528336e190331a95ca0bf4be85756c6457d2684d66abfa0ab468f0f6742a17a`
* Held settlements SHA-256 `b24181fec2de603cc60a1beb5d32e2f0084208e32b0e26c84c2a192f6ef00460`

The [tests](../../test_clock_crossing.py) check both ticket readings,
the complete endpoint comparisons, the held counts, every compatible
two-reader rank on the two-spare sample and the motion bounds. See
also the [earlier paired clocks](../paired_ticks/README.md).
