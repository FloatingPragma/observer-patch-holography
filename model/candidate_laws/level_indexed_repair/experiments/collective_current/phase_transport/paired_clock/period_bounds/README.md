# How far can the same clock calibration travel?

**Level-indexed repair v0.1 · 2b.** In four preparations of the [return circuit](../CIRCUIT.md), A and B can keep exactly the same clock settings from trial to trial. How long is B’s cycle compared with A’s? The sharp answer under the [twelve-receipt hypothesis](../PATTERN.md) is

    5/6 < P_B / P_A < 11/9.

Both sides of one remain possible, even if the stationary comparison C also keeps its settings. Two nearby readers U and V cannot both keep theirs. These are bounds on possible dates. Proper time and the final law remain open.

[The dispatch comparison](dispatch/README.md) measures the waits in local credits. It tests what an additional reading within B’s gap or a common flight duration could decide.

## Which readings are compared?

Use the [train archive](../circuit_train.json.gz) on bounded Level 202, rotation one, decreasing priority. Keep C on. The four words place two pairs in consecutive phases around the circuit. They were chosen for this analysis after acquisition. A is 65180, B is 65155, C is 65266, U is 65158 and V is 65157. Each subscript counts receipts in that reader’s own book.

Assume each of the 85 readers can assign strictly increasing dates to its receipts with twelve repeating positive gaps. Its period P is the duration of those twelve gaps. The gaps can be unequal. Impose all internal payments matched by directed ordinal and every positive credit report from the two registrations on matched copies. A payment puts the sender’s last preceding receipt before the recipient’s new receipt. Issues need no fixed duration. Exterior paths add no constraints here.

| Occupied phases | Mask with C | Possible P_B / P_A |
|---|---:|---|
| 0,1 | 19 | (3/4, 4/3) |
| 1,2 | 22 | (5/7, 4/3) |
| 3,0 | 25 | (3/4, 4/3) |
| 2,3 | 28 | (3/4, 7/5) |
| All four trials with A and B keeping their respective gaps | | (5/6, 11/9) |

The joint test keeps each reader’s first gap aligned with the first receipt across trials. A and B may reset their origins separately in each trial. Other readers may choose new gaps in each trial.

## What tightens the bounds?

In table order the marks give four enclosures.

    B9  < A9  < A24 < B27
    B12 < A12 < A18 < B21
    B6  < A6  < A27 < B30
    B3  < A3  < A21 < B24

Together the inner intervals cover each A gap five times and the outer ones each B gap six times. Thus 5 P_A < 6 P_B. A second sum of fifteen weighted comparisons gives 9 P_B < 11 P_A. Both sums cancel every reset.

To see the limit of transfer, compare direct payments between U and V.

    Mask 22     V1 < U1 < U12 < V11
    Mask 28     U2 < V1 < V12 < U12

The first puts U’s duration from 1 to 12 below V’s. The second reverses it. Even without periodicity, shared gaps at both readers would contradict strict order. Changing time origins cannot repair that contradiction. Different gaps, a changed alignment or a different rule for comparing durations could change the conclusion.

## Exact check and sharpness

Run `python -IBS check.py` here with Python 3.11 or later. The [checker](check.py) reads the hash-checked train records. Linear programming found the [certificates](bounds.json). Verification uses only standard-library integer and rational arithmetic.

Write receipt 12k+r at date t(r)+kP for 1 ≤ r ≤ 12. Each certificate row lists a positive multiplier, the trial mask for a joint test, then two station and receipt pairs. Stations index the sorted chart coordinates from zero. The checker verifies each strict comparison, adds it with the indicated weight and cancels all t values, all permitted origin shifts and every period except A’s and B’s.

For each endpoint the checker constructs dates allowing equality in the comparisons. At fixed integer periods it raises each date to satisfy its incoming lower bounds and verifies the resulting dates against every comparison. A separate assignment with periods of 12,000 arbitrary units satisfies all comparisons strictly. In that assignment each individual receipt interval at A, B and C is exactly 1,000. This checks that the [uniform step hypothesis](../return_phase/ENERGY.md) is possible on these cuts. The endpoint assignments allow nonuniform gaps. The joint assignments even keep all dates of A, B and C fixed across trials. Rescale each assignment to P_A = 1. Mixing either endpoint assignment with any positive share of the strict one preserves strict order and gives every intermediate ratio. This proves sharpness for the stated records and assumptions.

For the [three-gap comparison](../return_phase/SPACING.md) the checker also assigns A each permutation of 500, 500 and 2,000 on repeat, with the same period of 12,000. B and C can either keep uniform gaps of 1,000 or use the same pattern as A. Each assignment is checked against the full joint list of strict comparisons.
