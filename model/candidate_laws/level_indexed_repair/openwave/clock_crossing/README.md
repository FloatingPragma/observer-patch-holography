# The same two records in a different causal order

**OW-27 · 2a and 2b · HOLD.** [OpenWave's published OPH entry](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md#L465) scores Interval Echo. This test is on level-indexed repair. It passed the clock test and **failed the signal test**. All 204 runs admit an explicit account with stationary observers, constant flight times and straight links.

[Design and controls](DESIGN.md) · [Protocol on main before acquisition](https://github.com/FloatingPragma/observer-patch-holography/tree/c0bfd88cb3068a8199d972f6d5b7d2cef18c1d7f/model/candidate_laws/level_indexed_repair/openwave/clock_crossing) · [Independent clock budget test](ACTION.md) · [Review](REVIEW.md)

## Reproduce

Run **python3 -IBS headline.py** here with Python 3.11 or later. It uses only the standard library. Add **--json** to print all 34 comparisons and the paths. [Source](headline.py) · [Full local words](words.json.gz) · [Receipt](RECEIPT.json)

Run **python -IB acquire.py** here in the reference model's environment with NumPy and a C compiler to repeat the native experiment. The program checks the frozen inputs and compares all 204 records under both worker loop orders and against the decompressed archive. Each row stores priority, variant, mark switch, arm and six consecutive segments. The eight hexadecimal words per segment follow the station order in [PREREG.json](PREREG.json). In each byte the lowest three bits name the outgoing door 0 to 2 or incoming slot 3 to 5. The other bits carry the labels. Variant zero uses the original hands. Variants 1 to 16 advance one hand by one or two positions in station order.

## The clock observation

A and B move the same six purchases between 10 and 3 in opposite orders. Every purchase starts after clearance. There are no grants at 19 or 40. The two unmarked runs give **identical local payment records** at each of 19 and 40. But when everybody compares records, each pair of the selected events has a definite causal order and **all three orders reverse**. This holds for both original priorities and all 32 perturbations.

The table uses the original hands. Read a cell such as (20, 22) as follows. Receipt 20 at 40 precedes the event at 19. That event precedes receipt 22 at 40. Both are strict relations from the books. There is no common time origin.

| Receipt at 19 | Selected receipt at 40 | Bounds at 40 in A | Bounds at 40 in B |
|---:|---:|---:|---:|
| 9 | 9 | (20, 22) | (2, 5) |
| 40 | 39 | (32, 37) | (47, 54) |
| 71 | 71 | (80, 85) | (65, 67) |

In `cones`, link consecutive entries of each book, then each issue to the receipt of the same directed occurrence. Propagate the two largest known local counts in this partial order. No link is added for a clearance. The bounds use the latest comparable earlier receipt and the earliest comparable later receipt at 40. In `changes`, take the longest alternating sequence on every rectangle of receipt indices. Either a boundary index is skipped or the final pair extends an opposite sign on the strictly smaller rectangle. The longest sequence has length three in every comparison. The split-funding null compared with itself gives zero.

If both local clocks assign the same strictly increasing dates to identical local histories in A and B, any two static affine time transfers would have a difference with signs +, −, + at the three dates of 19. No affine function has those signs. The conclusion holds for unequal local units and arbitrary origins. It requires the stated transfer of the local date assignments.

**Magnitude under a further calibration.** Suppose only 40 has equally spaced receipts with the same spacing in both trials. Let $a_1,a_2$ be the increases on 40's clock assigned by a comparison map to the two successive intervals of 19 in A, and $b_1,b_2$ the corresponding increases in B. In units of one such gap, $a_1<17$, $a_2>43$, $b_1>42$ and $b_2<20$. Thus
$$
 \frac{a_2 b_1}{a_1 b_2}>\frac{43\cdot42}{17\cdot20}>5.31.
$$
The same combination cancels both durations of 19 when comparing the ratios of average rates if its dates transfer too. The lower bound over all 34 settings is 4.3. These ratios are conditional predictions about clock comparisons. The uniform duration of a credit is unverified.

## What happened to one marked signal

Place a bit at 19 and a different bit at 40 before the first purchase on fresh copies. Follow the first registered delivery of each bit. Both original priorities give the following results. The far observer counts from its own first receipt. The receiving relay records the incoming contact one step earlier.

| Origin → receiver | First receipt in A | First receipt in B | Incoming neighbour in A | Incoming neighbour in B |
|---|---:|---:|---|---|
| 19 → 40 | 9 | 2 | 10 at 23 | 10 at 23 |
| 40 → 19 | 2 | 7 | 3 at 8 | 3 at 8 |

For example the third issue of 19 carries its bit to 8. In A with ordinary priority it continues through 3, 10, 23 and 40 on their respective receipts 23, 16, 27 and 9. B uses the same route through their receipts 7, 12, 5 and 2. Copies can take other paths. The replay reports one first registered chain, with its issue and receipt numbers. A tie means that several copies first arrive in one intake. The registered order resolves the entries, leaving physical precedence within that group unmeasured.

The date changed in all four default comparisons. The incoming neighbour changed in **zero**. Both changed in 17 of the 64 perturbed comparisons. Seven of these 17 involve a tie. Five changes survive both priorities with no tie, from 19 in variants 1, 4 and 5 and from 40 in variants 2 and 8. Those variants cannot replace the original prediction.

On all arms the same signed contacts occur with the markers removed. Changing the communication rule to disallow relaying leaves those contacts intact but loses both distant marks. Flipping one incoming label at 40 fails byte comparison. The signal experiment adds information. The clock result transfers to the marked copies only for clocks insensitive to those extra labels.

## A counterexample that reproduces the entire archive

[Flat replay](flat.py) assigns one possible set of dates to the same eight observers. Lay out a regular hexagon with two unit extensions. In triangular coordinates the squared distance is $x^2+xy+y^2$. Every measured link has length one. A message moves along a straight segment at unit speed. A relay may keep the information and send a copy on a new segment.

At the level of batch dates, an arriving batch wakes the receiver one time unit after arrival. A sender with surplus schedules its own retry four units after sending. Merge coincident requests into one visit. An initial purchase starts its source, and the split control staggers the two opposite lanes by two units in the specified first-lane order. No observer has to count intervening idle periods in its signed word. This is an alternative effective description, with chosen intervals between purchases. The code iterates pending arrivals and appointments only.

To check strict local order, refine each send date by $(3r+s+1)/100$, where r is the sender's zero-based rank in the specified priority and s the zero-based issue within its visit. Give the receipt exactly the same offset. The largest offset is 0.24. This orders same-batch arrivals by the registered priority and preserves every strict separation between batches. Each internal flight still takes exactly one. The refined delay from a receipt to a later issue may vary within these offsets. All 204 complete sets of eight words agree, including labels. The collector has no journal.

Where does this evade the clock proof? Even with identical unmarked words, the idle intervals differ. For example, in this particular fit, 19 takes 320 units from receipt 9 to 40 in A and 524 in B with the original priority. These are assigned durations. A clock read independently of incoming payments could tell the difference. The [energy comparison](ACTION.md) gives a second way to test static timing without transferring any clock assignments from trial to trial.

The measured change in receipt count is therefore insufficient to infer gravitational delay. A change in the last relay would also be insufficient to infer bending on these records. To claim OW-27 a physical comparison must separately identify first light, measure local incidence angles and calibrated durations, control motion, and link both effects to the same source with the straight propagation alternative excluded.
