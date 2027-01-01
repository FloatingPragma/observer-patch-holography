# Which return did U have to wait for?

**2a and 2b · Level-indexed repair v0.1.** On mask 28 U’s next
intake comes one opportunity later than its local list suggests.
Three readers can establish this from four payments. Counting the
missing opportunity removes the [U–V obstruction](../MEMORY.md) and
gives a family of clocks compatible with all 85 books. Its pricing
is a hypothesis. The books fix an integer count here and leave the
elapsed duration open.

## The short test

Numbers here count operations, including issues. A horizontal arrow
is a payment. A comma joins two operations of one service block.

    U4 → V1, V3 → A4, A5 → V5, V6 → U6

On the [registered opening](../../../circuit_run.py) each active reader
starts with one unit, with up to three additional units on the issuing
lane. The [registration](../../../../../../paired_ticks/acquire.py)
preserves lanes. In [ordinary alternating service](../../../../../../../service.c)
an initial surplus clears on the first visit. Each subsequent intake
of one to three payments finances exactly that many issues on the next
visit. Group each uninterrupted run of receipts with those issues.
An initial run of issues forms its own block. The last intake may be cut
before it pays.

Give the block at the receiving end of a payment an ordinal **G** one
above the issuing block’s. Walking against a payment subtracts one.
The relation follows because the two lanes alternate and the receiving
block must pay at its next opportunity. Successive blocks of one reader
differ by two plus twice the number of missed intakes. This uses a
specific service rule. No scheduler reading enters an observer’s clock.

From U4 to U6 the chain gives a difference of four. U5 is another issue
in U4’s block. U6 starts the very next block. Thus **one intake was
empty**. Charging a price only when an operation appears missed this
distinction.

## The proposed price

Use one issue as the unit, t > 0 for each consecutive receipt and p > 7
as in [N’s driven comparison](../MEMORY.md). Let r count receipts and k
count issues since the latest receipt, starting both at zero. With
a free origin o per reader and preparation, assign the date

    o + (p−t) G/2 + t r + k.

Each issue advances it by one. At a new intake preceded by k issues
and s missed intakes, it advances by p−k + s(p−t). Thus a missed intake
adds p−t. On the U–V comparison the earlier weighted sum of three
issue dates minus receipt dates was 7t+14. The correction at U6
changes it to 14+14t−7p. On the two longer U and V spans the extra
counts agree and cancel.

[The replay](clock.py) matches each directed payment by ordinal, then
checks every signed path using differences on a spanning tree and every
remaining edge. In each bounded 202 panel, 79 readers have all blocks
in one connected component per reader, including Y, Z, U and V.
For the others the replay verifies an extension obeying the minimum
two-step separations and lane parities. It claims no unique gap across
disconnected components. Every tested payment fixes a difference of
one in **every** such extension. Reported credit marks are also checked
against the latest inherited receipt in the 85 books.

## Which prices work?

For an issue at X after receipt r, with issue rank k, arriving on
receipt j at D, strict order requires

    2(o_D−o_X) > 2k + [1 + 2(r−j)] t − p.

Use the [four archived panels](../INTAKE.md), rotation one, decreasing
priority, and the [previous controls](../RETURNS.md). In addition to
p > 7, each row gives the exact condition for all internal transfers.

| Preparation | Required p |
|---|---|
| Bounded 202, all four masks, including the local B and U priority switches | > max(6+2t, 3+3t) |
| Bounded 202, mask 28, all priorities increasing | > max(6+t, 5+2t) |
| Whole Level 5 preparation, mask 28, decreasing priority, 85 retained readers | > max(6+2t, 2+4t) |

Two payments in opposite directions cancel the origins. On decreasing
mask 28, Y16 → A13 and A18 → Y17 give the first bound. U4 → V1 and
V18 → U16 give the second. For each panel the checker finds both
necessary bounds this way. To prove sufficiency it constructs weak
integer origin assignments at t = 0, the intersection of the two
boundary lines and the final line’s direction. Interpolation and
addition of that direction cover the whole boundary. Increasing p
makes every transfer strict. Local steps are positive since p > t.

For a concrete example, set **p = 8, t = 1/3** and all o = 0.
In sixths of the issue unit the dates are 23G + 2r + 6k. The replay
checks all 21,312 internal payments in the four panels and repeats the
test on 19 archived controls, including the overlapping earlier
prefixes. No new runs or independent trials are counted here.

## Comparing two issue-to-receipt durations

For a fixed direction the delay is D − k − t(r−j),
where D contains both origins. On mask 28 the last four
payments from V to U fill this table. Entries give the operation
numbers at V and U.

| Issue rank | r−j = 0 | r−j = 1 |
|---|---|---|
| 1 | 126 → 126 | 133 → 132 |
| 2 | 144 → 144 | 138 → 136 |

Top minus bottom is one issue unit in either column. Left minus
right is t in either row. These same differences occur elsewhere.
Z126 → Y126 takes one issue unit longer than Z139 → Y140.
Y144 → Z143 takes t longer than Y138 → Z135. The pairs of ranks
and credit differences occur on all four masks. This is a consequence
of the proposed clock for **recording** a message. It includes any
time waiting for the recipient to record it.

## A comparison that survives priority changes

Between every recorded operation i and i+24 at Y, Z, U and V on
bounded 202 the changes in (G,r,k) are (16,12,0). Y and Z start
eight new intake blocks. U and V start seven and miss one. The
assigned duration is **8p+4t** for all four readers, including the
priority controls. On Level 5, Y1 to Y25 still has those differences,
while Y19 to Y43 has (16,12,1). The latter costs one extra issue
under every assignment.

If the same issue unit and p transfer to N’s 14-receipt window, the
ratio (8p+4t)/(14p) lies strictly between 4/7 and 2/3 for the bounded
202 panels. Requiring compatibility with Level 5 as well lowers the
upper limit to 9/14. The example gives 7/12. This comparison supplies
neither an independent travel duration nor evidence that a driven
and a free issue have the same physical price. It leaves the
[separate W timing problem](../MEMORY.md#what-w-can-time-after-comparing-its-book-with-n)
open.

Run `python3 -IBS clock.py` here with Python 3.11 or later.

[Timing a direct reply](ECHO.md) applies these clocks to four marked
round trips, including a change of issue rank at fixed contact.
