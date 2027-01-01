# Can equal flight keep the first reply under one turn?

**2a and 2b · Both short [occupied preparations](../README.md), bounded
Level 202, seed 1477.** Suppose every matched payment takes the same
positive duration d. Even then 16 can spend a whole turn or more
answering 7, **exactly when d is less than 1/148 of 7's turn**.
This is a possibility bound. The books alone do not set d.

## The full range

Use the [recorded issues and returns](../README.md#the-records).
Take the first 74 launches A from 7 to 16 and the first 87 issues B
from 16 to 7. Give each series a steady period, p at 7 and q at 16.
Leave all other phases free. Use p as the unit, put A₀ at
zero for this comparison and write q = 1+y. If the first handling
time at 16 is h, equal flight gives

    launch Aⱼ = j            receipt Xⱼ = j+d
    reply  Bⱼ = j(1+y)+d+h   return  Cⱼ = j(1+y)+2d+h.

For j = 0 through 73 the reply follows the receipt. For j = 0
through 72 the return precedes the next launch. Since both gaps
are affine in j, checking the endpoints gives

    d > 0,   h > 0,   h+73y > 0,   h+2d < 1,   h+72y+2d < 1.

These conditions suffice **on both complete histories**. At d = 0
the weak region in (h,y) has corners (0,0), (1,0), (1,−1/73)
and (0,1/72). At larger d that quadrilateral scales by 1−2d
until it collapses to (0,0) at d = 1/2. The [reader](read.py)
extends all five vertices to every operation, allowing ties at
the boundary. It dates each receipt at its issue plus d and checks
every local order. Normalize each assignment by its p. Every
interior point is a convex combination with positive weight on a
strict control below and remaining weight on the vertices. Mixing
the dates preserves every equality and makes every local gap strict.

To reach h ≥ q requires h ≥ 1+y > 1−h/73, hence h > 73/74.
Together with h+2d < 1 this requires d < 1/148. Conversely, for
any such d choose 73/74 < h < 1−2d and −h/73 < y < h−1.

## Controls in integer units

| p | q | h | d | 7's first round trip | 16's handling in its turns |
|---:|---:|---:|---:|---:|---:|
| 12 | 12 | 4 | 2 | 8 | 1/3 |
| 12 | 12 | 2 | 3 | 8 | 1/6 |
| 10,000 | 9,980 | 9,984 | 3 | 9,990 | 9,984/9,980 |

All three work with strict order on both preparations. The first two
give the same duration for all 73 enclosed trips. A local
comparison does survive. The trip 7.4 → 0.1 < 0.2 → 7.5 lies inside
7.2 → 16.1 < 16.2 → 7.6. Subtracting the same 2d leaves 16 handling
its payment longer than 0 by the sum of 7's gaps 2–4 and 5–6.

## The two proposed phase shapes fail on the third observer

Now impose the [earlier phase convention](../../../opening/README.md)
on 7, 16 and 18. Rotate the first complete issue triples 120, 012
and 201 respectively to 012. Keep receipts in priority order. Give
the six phases 0,a,v,r,s,t successive gaps a,b,c,k,b,f including
the wrap to period T. Compare two paths on **the same copy**.

    7.8 → 16.3  < 16.8  → 7.12
    7.9 → 18.12 < 18.16 → 7.13

Both lines repeat with six added to every index. Constant outward
flight equates the periods because successive launches and successive
receipts are each a turn apart. Subtract the inner span from the outer.

| Via | At 7 | Handling | Two flights |
|---|---|---|---|
| 16 | s | T−r+v | c−b−f |
| 18 | t−a | T−r+a | c+b−a−f |

The difference is 2b−a. Both the 17- and 19-position shapes need
five slots via 16 and eight via 18. Holding only 7 and 16 to their
shapes lets every payment take 5/2 slots on both books. Thus it is
the joint phase assignment and common flight that fail. Neither
equal flight nor those phases are measured. No flight time on the
ordinary shot follows from this comparison.

Run `python3 -IBS read.py` for the 73,908 matched payments across
the two short preparations.
