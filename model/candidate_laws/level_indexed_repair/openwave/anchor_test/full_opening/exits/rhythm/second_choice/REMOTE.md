# What does the qubit predict for the other receiver?

**2a and 2b · OW-03.** On the [four balanced pools](README.md) one unit suffices to expose the limit of the qubit description. Ask 5170 who pays first. The qubit predicts a yes rate of **1/4 in each of two pools**. The recorded rates are **1/2 and zero**. The fit to 4720 alone stands.

[Replay](remote.py) · [Native purchases](../../../../../../openRSI/thermal/shells/paid_return.json.gz) · [Clock and order tests](../../../../../../openRSI/thermal/shells/PAID_RETURN.md)

## A single extra arrival reading

On the bounded Level 202 opening 1477, stock one and placement zero, clear 8,192 each at 732 and 2124 together. Use the four releases 5636, 5873, 3142 and 6114, in order of the bit pairs EL = 00, 01, 10 and 11. Each pool weights the two releases with the selected bit value equally. The untouched input books match across these releases at A = 5170 and B = 4720.

Give B one unit after entry 3 at credit 331, the [early test](README.md). Ask whether A receives from 4947 at credit 216, its first new receipt. On 5636 the answer is yes. On the other three 5401 pays first. The totals by contact at both stations agree across the four trials. On 5636 the replay matches six payments from B's fifth entry through 4509, 4724, 4511, 4726 and 4947 to A's first. This establishes precedence. No elapsed time enters.

| Pool | E0 | E1 | L0 | L1 |
|---|---|---|---|---|
| Qubit | Calibration | Calibration | 1/4 | 1/4 |
| Recorded | 1/2 | 0 | 1/2 | 0 |

The E pools fix the diagonal of A's yes effect in B's calibrated early basis. Positivity forces its off-diagonal entry to vanish because the second diagonal entry is zero. Both late states have equal early populations, giving the prediction without either late rate. This is a retrospective check requiring the same qubit to carry all preparation information to both readers.

**A sharp error bound.** Keep B's tests exact. For the two records on the same trial the yes effect at A splits by B's early answer. Each part is positive and bounded by the corresponding rank-one projector. Their sum is diagonal, even without calibrating A. Both late pools must therefore give the same rate, so at least one of A's marginal rates must miss by **1/4 or more**. The calibrated diagonal above attains this bound.

Even if we drop joint consistency and fit A separately, the minimum worst error is $(2-\sqrt{2})/8$. Average any candidate effect with its conjugate by the Hadamard matrix exchanging the two bases. The target rates are symmetric, so this cannot increase the worst error. Call the common zero-pool and one-pool rates p and q. The off-diagonal entry has real part $(p-q)/2$, hence $(p-q)^2\le4pq$ by positivity. For error e below 1/4, $1/2-e\le p\le(3+2\sqrt{2})q\le(3+2\sqrt{2})e$. Equality works with real off-diagonal entry and trace 1/2.

**Move the grant.** At entry 7 A always receives from 5401 first and fourth. At entry 9 all four signed books at B coincide, yet A's fourth receipt is from 4947 on 5636 alone. On the wider eleven releases the early first receipt also picks out both releases of type 00. All these comparisons hold at both intake priorities.

## How many dimensions?

**Three suffice** on the balanced pools. The [three-dimensional construction](DIMENSION.md) measures the four cells and, for each setting, returns the corresponding pair of signed books. The checker compares their exact joint distributions for grants at entries 3, 5, 7 and 9. The qubit failure makes three minimal. A classical pair of bits also works.

**Four are necessary if forgetting either label must leave the same density matrix.** Restrict to its support. As in the [mixture argument](DIMENSION.md#when-four-dimensions-are-necessary), each binary test has sharp projectors there. A's yes effect vanishes on the E1 and L1 pools, so its nonzero support lies in the intersection of the E0 and L0 subspaces. Neither subspace can contain the other. They have equal weight and are distinct by the cross odds.

In at most three dimensions both must therefore be planes. The E1 and L1 pools then occupy distinct lines. Each line has eigenvalue 1/2 in the common density matrix by its pool decomposition. These lines span two dimensions, exhausting trace one and leaving nothing for the intersection. Four dimensions suffice by diagonal mixtures over EL.

Run `python3 -IBS remote.py`. The checker compares the stored purchases to the local repair at both priorities. This test challenges the range of a statistical description. A physical rest frequency and an origin for quantum probabilities remain open.
