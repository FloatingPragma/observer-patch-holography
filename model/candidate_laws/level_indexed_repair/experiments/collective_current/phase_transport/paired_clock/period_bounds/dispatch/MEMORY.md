# Can the particle lab’s clock time a free return?

**2a and 2b · Level-indexed repair v0.1.** One positive rule for elapsed
intervals preserves both measured decay comparisons in
[N’s driven lab](../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/README.md)
and orders both [free readers Y and Z](INTAKE.md). It fails at U and V.
There is a sharp answer to how far back a particular kind of local clock
has to look in N’s book. A common physical unit remains open.

## Seven previous operations are necessary and sufficient at N

At N (33358336), start at lifetime receipt two. Read the uninterrupted
record up to every fourteenth new receipt. Test whether these windows
can all have one duration **while every operation advances time**. Give
each step a positive price determined by its code and the last m codes,
with the same rule at every position. Codes 0,1,2 are issues and 3,4,5
are receipts. The input is this stream alone.

The short tour has 144 windows per mounting. For instance window 58
is the word of window 4 with an extra 012 at its beginning. Both have
fourteen separated receipts. Counting issues at a fixed positive price
would make window 58 longer. The 2,305 windows of the long tour settle
the memory question.

1. At each operation record the seven codes ending there, preserving
   the actual history across cuts. Number the windows from one.
2. Pool windows **331, 632, 917**. Subtract the multiplicities from
   **1399, 1854, 2268**. Exactly three strings remain, one each of
   0120120, 1201201 and 2012012. The [integer check](memory.py)
   verifies this separately on both mountings.
3. For m ≤ 6 the first pool must take longer, yet each pool contains
   three equal-duration windows. This is impossible.
4. Conversely N never issues more than seven times consecutively in
   these records. Price an issue at one. After k consecutive issues,
   price the receipt at p−k with p > 7. The previous seven codes suffice
   to compute k. Each receipt in the windows follows at least one
   issue, so every window costs **14p** with all steps strictly positive.

The two tours cover 4,898 windows counting both mountings. The same clock
also preserved the 14p duration on all 3,192 intervals in the
[three donor assignments](../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/ROTATION.md)
on those mounts. These cuts end at N’s receipt, which can precede the
last buyer payment in that experiment.

The lower bound
is on a fixed sliding window of codes. An internal counter, a clock
reading another register or a different input could have different
memory requirements. Equal duration at the cuts is the proposed
calibration. The observations establish equal counts. The two decay
factors per fourteen receipts are unchanged by construction.

## Where the free comparison adds information

On receiving a payment immediately after another receipt, charge t > 0.
N’s test leaves t unrestricted. Apply the same rule on the four
decreasing-priority Y–Z preparations. Starting a book with a receipt
uses t by convention. This shifts only the choice of origin.

Let b count receipts following an issue, a count other receipts and k
count issues since the last receipt. The proposed local date is

    origin + a t + b p + k.

In the [85 books](intake.json.gz) project strict order onto Y (65183)
and Z (65176). For each operation at one, follow its recorded past to
the latest entry of the other. For every increase of this last index
subtract the recipient’s date from the earlier date, omitting origins.
The same sets occur on each mask.

| Earlier reader | Differences before origins |
|---|---|
| Y | 2t−p+1, 3t−p+1 |
| Z | 1−t, 1−2t, 2−3t, 2−2t, 2−t−2p |

For h equal to Z’s origin minus Y’s, the exact condition is

    3t − p + 1 < h < min(t − 1, 2t − 2).

As in the [first projection](INTAKE.md), preserving these comparisons
suffices to date the other 83 books freely. With p > 7 the region is
nonempty exactly when **0 < t < (p−2)/2**. The same h even works across
all four openings. At p = 8 and t = 2 one can take h = 0. This is
one example in a continuous family.

Between recorded operations i and i+24 at Y and Z, (a,b,k) advances
by (4,8,0) for i = 1 through 120. In
the proposed common units, its duration relative to N’s interval must
satisfy

    4/7 < (4t + 8p)/(14p) < 5/7.

The example gives 72/112. These are separate preparations with a
hypothesized common issue unit. The records do not exchange an
independently priced pulse between the two laboratories.

## A new test and three exclusions

A single receipt moved ahead of an issue can turn one of the fourteen
receipts into a consecutive receipt. If the window endpoints and other
counts stay fixed, the new duration is 13p+t. Its ratio to the old
duration must be **strictly between 13/14 and 27/28**. At (8,2)
the forecast is 106 instead of 112. Taking (8,8) gives 112 and fits
the original N windows equally well. The [word check](memory.py)
uses the proposed exchange after credit 962 of the short tour. A
distinct measurement of elapsed time is needed to choose a clock.

* Giving **both Y and Z** uniform receipt intervals fails even with
  separate rates. On mask 19 the newly registered marks give
  Z55 < Y56 < Y63 < Z61 and Y64 < Z62 < Z67 < Y68, here counting
  receipts. Uniform intervals y and z would require 6z > 7y and
  4y > 5z. This rules out transferring the (8,8) clock to those readers.
* On the earlier whole Level 5 comparison two paid paths require
  h > 3t−p+1 and h < 2t−p−1. They cannot both hold.
* On the **same bounded 202 mask 28** take U4 → V1, U28 → V25 and
  V6 → U6 in operation numbers. Add the three earlier-minus-later
  differences with weights 6, 1 and 7. Even with separate parameters
  per reader and issue prices eᵤ and eᵥ, both origins and both p
  terms cancel. The sum is **5tᵤ + 2tᵥ + 7eᵤ + 7eᵥ**. It must be
  negative by the three payments and positive by the clock rule.

Run `python -IBS memory.py` here. These tests concern a clock assigned
to local operations. They establish neither absolute transit times
nor the energy of a freely propagating mode.

## What W can time after comparing its book with N

Keep the original longer tour, before any intervention. On each mounting
W (32670721) has two receipt gaps with **the same 236 codes through
the opening receipt and the same two codes 05 through the closing one**.
The next older code differs. This pair was found by searching the books.
What can W learn by asking N to identify the corresponding tickets?

For each endpoint, the left bound is the N issue paying W. The right
bound is the N receipt of a later issue by W. In the table N and W
indices are lifetime receipt counts. The added numbers count N’s
issues since that receipt, in the proposed unit. Each bound is strict.

| W endpoint | After | Before |
|---|---|---|
| 26275 | N30323 + 1 | N30324 |
| 26276 | N30324 + 3 | N30325 |
| 26647 | N30756 + 7 | N30757 |
| 26648 | N30759 + 1 | N30760 |

For the first pair the N to W payments are numbers 26274 and 26275
in the retained tour. The W to N payments are 11763 and 11764.
For the second pair they are 26646 and 26647, then 11923 and 11924
respectively. The checker matches directions and ordinals on both
signed books. It never uses the controller’s ordering to date an issue.

With N’s assigned receipt period p, subtraction gives

    3 < W26276 − W26275 < 2p − 1
    2p + 1 < W26648 − W26647 < 4p − 7.

For p = 8 these are (3,15) and (17,25). Even equal receipt spacing at N
alone puts the gaps on opposite sides of two N periods, by order.
Thus no W clock assigning each step from the current and at most 236
previous operation codes works with that N calibration. The bounds
allow arbitrary positive delivery delays. Their disjointness uses
neither an origin at W nor a shared constant rate there.

This is a lower bound on the history required by that W reader.
It leaves dependence on earlier records, a retained internal counter,
a local measurement of waiting, or unequal spacing of N’s individual
receipts within the fourteen-receipt intervals. The two decay comparisons
at the interval boundaries alone cannot choose between them.
