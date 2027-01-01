# How uniform can two receipt clocks be?

Ada’s credits 3 and 4 enclose Bea’s credits 4 through 6. On another exchange Bea’s credits 2673 and 2674 enclose Ada’s credits 2681 through 2684. Thus one of Ada’s intervals is longer than two of Bea’s, and one of Bea’s is longer than three of Ada’s. The two books alone require a wide variation of receipt intervals in any common dating. This comparison uses the **complete** Level 4 books at seed 1477, as a retrospective check after the [withheld return](PLAN.md).

Give each observer its own positive nominal interval. Require each of its actual receipt intervals to be within a fractional tolerance ε of that observer’s nominal interval. For Ada and Bea the sharp condition is **ε > 42.0204%**, rounded, with the exact threshold (√6 − 1)/(√6 + 1). Different origins and an arbitrary overall scale are allowed. The question is whether some assignment of dates fits both books. Distances, propagation times, service delays and the clocks of other observers are unconstrained in this test. It tests the incoming-credit clock, leaving a grouped or independently measured clock open.

## Reading the bounds from the books

For observer A’s credits i < j let k be the first credit of B that shows A’s stamp i or later. Let m be the latest B stamp already present at A’s credit j. When m > k the span of j − i intervals at A strictly contains m − k intervals at B. Write M(A,B) for the maximum of (m − k)/(j − i) over these spans. Each stamp carries the latest known receipt of its author and each recipient takes the maximum. Induction over the matched payments therefore accounts for every inherited order between the two receipt sequences, including indirect reports. A jump over an ordinal still certifies the earlier receipt. Equal dates are allowed only for incomparable records.

| Partner B of Ada A | M(A,B) | M(B,A) |
|---|---:|---:|
| 7 (Bea) | 2 | 3 |
| 25 | 2 | 5/4 |
| 8 | 2 | 3 |
| 50 | 739/752 | 2 |
| 32 | 1202/1243 | 155/103 |
| 194 | 851/913 | 447/244 |
| 200 | 493/592 | 561/233 |
| 151 | 176/263 | 41/12 |
| 781 | 22/61 | 329/54 |

Each line is a separate pair comparison. A calibration of all ten clocks together would have to satisfy additional comparisons. The [integer replay](periods.py) prints the enclosing witnesses, checks all reported precedences, and constructs calendars at a factor less than or equal to 0.0001 above the limiting factor for each pair. It takes only the two lists of reported stamps.

## Why the bound is sharp

Write F = (1 + ε)/(1 − ε), and let a and b denote the lower allowed interval lengths at A and B. The upper bounds are Fa and Fb. Each enclosure requires

    Fa > M(A,B) b,      Fb > M(B,A) a.

For the positive maxima here, such an a and b exist exactly when F² > M(A,B) M(B,A). Choosing a = 1 and b strictly between M(B,A)/F and F/M(A,B) suffices.

To see why all the constraints can hold together, draw a directed edge u → v of weight w for the requirement date(v) ≥ date(u) + w. On A’s chain put a forward edge of weight a and a backward edge of weight −Fa between each consecutive pair. Use b and −Fb on B. At each strict increase of a reported stamp add an edge from the reported credit to its reader with a common small positive weight δ. The chains imply every other stamp comparison.

Every simple cycle meeting both chains crosses exactly twice. Indeed its disjoint runs along one chain occupy disjoint intervals of indices, so the runs have a linear order on that chain. The edges from A to B preserve this order because only strict stamp increases were retained. The same holds from B to A. Thus passage from each A run to the next A run in the cycle gives an increasing permutation of a finite linear order. It fixes every run, so a simple cycle has only one run on each chain.

A cycle going backward on one chain and forward on the other gives exactly an enclosure inequality, with room for the two δ margins. With both runs backward the negative sum also allows two small margins. A cycle with both runs forward would contradict the recorded order. A run of zero length is allowed in this argument. The finitely many cycles therefore permit some common δ > 0. Cycles entirely in a chain have nonpositive weight. Longest path weights from an added origin with zero-weight links to every credit now give feasible dates. Unmeasured records can be inserted in causal order between dated events because every inherited strict precedence holds.

For the numerical witness the replay chooses a rational F immediately above the threshold, scales all bounds to integer multiples of four and uses δ = 1. It rechecks every resulting interval and every stamp inequality directly. Rescaling all dates fixes any one positive reference interval. This feasibility result concerns order alone. Requiring fixed flight times or bounded handling in physical units adds constraints.
