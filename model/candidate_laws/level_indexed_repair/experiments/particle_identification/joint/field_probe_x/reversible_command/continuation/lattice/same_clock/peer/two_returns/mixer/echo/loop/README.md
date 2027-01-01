# How much variation must Y's clock allow?

**2a and 2b · A test within each [reverse echo](../README.md#reverse-the-move-and-remove-the-clock-origins).** Even with arbitrary waiting, a steady sender and a steady Y cannot both describe these records. An allowance of **half a sender period** at every Y receipt works on the first-early release and fails on the first-late release. Each result holds at both Level 202 placements. The [one-move controls](../books.json.gz) admit steady clocks throughout the comparison.

Take the VS opening at P 662994 and FS at P 1728332. P gets 56 extra units after 28. On the [two-move copies](../double.json.gz), F gets 1, 7, 1 after its P receipts 65, 69, 82 or 66, 69, 81. Both P and D send to F. Let Uj denote **either sender's jth dispatch to F**, and Ym the mth receipt at Y. We selected dispatches 28–94 and receipts 22–70 after inspecting these histories.

Try one unit per dispatch interval at U and a straight line of arbitrary slope and origin for Y, with each Y date within E of the line in sender units. Give every delivery its own positive duration at least d, including any recording wait. Require strict order within each book. The exact feasible ranges are

| Release | Common lower bound on delivery | Allowed deviation at Y |
|---|---|---|
| First early | 0 ≤ d < ½ | E > 3/7 + 2d |
| First late | 0 ≤ d < ½ | E > 23/42 + 2d |

The bounds apply separately with either sender. The witnesses even work with both steady together. These are tests of proposed clock readings. No shared origin, global clock or fixed propagation speed is inferred.

[If neither sender nor receiver is steady](SPREAD.md), their respective longest-to-shortest interval ratios must have product above 99/91 on first early and 481/435 on first late. The bounds are sharp.

## Three paths force the result

Every copy gives **Y22 < U30, U68 < Y52, Y64 < U82**. Each comparison uses two payments via F and at least one positive local gap. For example at the first placement, counting local operations, the outside paths are

    Y45 < Y46 → F128 < F132 → P150 < P151
    Y129 < Y130 → F372 < F376 → P419 < P420

The middle path is P346 → F305 < F307 → Y105. On first late the additional P340 → F300 < F302 → Y103 gives **U67 < Y51**. The [reader](read.py) checks these orders for both senders at both placements.

In particular Y22–52 strictly encloses 38 sender intervals. Y52–64 fits strictly inside 14. Even a steady cycle of three Y receipts would have to last both more than 38/10 and less than 14/4 sender periods. Different fixed positions within that cycle cannot help.

Write L(m) for Y's straight-line estimate in coordinates where Uj has date j. For the middle path use (m,j) = (52,68) early or (51,67) late. The outside paths imply L(22) < 30 + E − 2d and L(64) < 82 + E − 2d. The middle requires L(m) > j − E + 2d. Interpolate linearly between the outside bounds to get

$$
E > b + 2d,\qquad b=\tfrac12\left(j-30-52\tfrac{m-22}{42}\right).
$$

If U also deviates from its line, replace E in this necessary inequality by the sum of both error bounds. On a steady sender an actual return via F between U30 and U31 forces d < ½.

There is a budget for **variable waits** too. Let the three actual gaps be G₁ = U30 − Y22, G₂ = Ym − Uj and G₃ = U82 − Y64. The same interpolation gives

$$
G_2+\tfrac{64-m}{42}G_1+\tfrac{m-22}{42}G_3\le 2(E-b).
$$

Thus at E = ½ early, this weighted sum of handling and delivery times is at most 1/7. Any common delivery floor must be below **1/28**. The comparison does not split travel from waiting.

## Why the bounds are sharp

For existence only, date both senders' dispatches by j. Use L(m) = 30 + b + 26(m − 22)/21. The reader propagates lower bounds over every local step and matched payment through settlement. It checks the corresponding upper bounds at all 183 selected events. The order used to solve these inequalities has no duration.

Allowing ties gives feasible witnesses at d = 0 and d = ½ with E = b + 2d. Interpolation gives the weak boundary. The reader also constructs a strictly ordered witness at d = 0, E = b + 1/84. For any requested interior point, choose a weak boundary point with slightly higher d and still smaller E. Mix in a sufficiently small positive share of the strict witness. The result satisfies every strict inequality.

Omitting the last two grants on each opening permits **exact** dates Uj = j and Ym = 4m/3 − 1/6 at d = 0. This checks that the test can accept steady clocks. The bounds concern the recorded local orders and deliveries. Extra constraints on flight or handling could narrow the ranges.

Run `python3 -IBS read.py` here to replay the eight releases and check all 120,134 matched deliveries. The [test](test_loop.py) also checks the half-period threshold.
