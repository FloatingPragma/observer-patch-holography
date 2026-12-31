# Can the work ruler and the clock describe the same flight?

**Each of 122 stations makes two purchases.** If handling takes a fixed time at each station, the [return clock](WEIGHED_PERIOD.md) rules out every strictly increasing conversion of these work lengths into travel times.

This result uses level-indexed repair v0.1 on bounded Level 202. The final law remains open. The test assumes the clock's repeatable passage delays, handling fixed at each station and transfer of the parked ruler to the free flight. Changing any of these assumptions can change the conclusion.

## 2a · What the stations read

Park the captured grant at N (32674335) on a copy of the [nine-reply apparatus](BOND.md). Its free book is empty. Returning one grant there reproduces all 1,092 payments of the original flight. Start each range purchase on a separate parked copy.

For a purchase of n at i, let U(i,j) count issues at j through settlement. This includes the payments to collectors. On each contact i–j use the symmetric work length L from the [advance plan](WEIGHED_RULER_PLAN.md).

    w(i,j) = U(i,i) + U(j,j) − U(i,j) − U(j,i)
    L(i,j) = √(w(i,j)/(3n))

| Purchase at each buyer | Numerators w on 163 contacts | Six-contact rings that rule out increasing travel time by direct comparison | Least maximum adjustment to the lengths for one common speed |
|---|---|---:|---:|
| 6 | 8, 10, 11, 12, 13, 14 | 22 of 42 | Above 2.8158% and at most 2.8159% |
| 12 | 20, 21, 22, 23, 24, 25, 26 | 28 of 42 | Above 1.5396% and at most 1.5397% |

The error bounds are deterministic. They describe the changes needed on these books. They give no estimate of the measurement uncertainty on another instrument.

## 2b · What the return clock requires

Let H(i) be a station's handling time and f(L) the travel time of a leg of work length L at this bid. A date offset may depend on the directed contact. On a round trip the offsets cancel. The [network calculation](WEIGHED_PERIOD.md) fixes the sum for opposite single-intake rebounds on every contact. Thus

    H(i) + H(j) + 2 f(L(i,j)) = R.

Take alternating sums around any even ring. Both H and R cancel. The alternating triples of travel times on a six-contact ring must have equal sums.

The first ring in address order runs from 32670721 through 32670726, 32670723, 33358340, 33358343 and 33358336, then home. At six grants the sorted alternating triples of w are (11, 11, 12) and (11, 11, 13). At twelve they are (20, 24, 24) and (23, 24, 25). Either comparison alone rules out a strictly increasing f at that bid.

**Even a nonmonotone function has little freedom.** Give each distinct numerator its own unknown transit time. The 42 ring equations have rank four on six unknowns at the lower bid and rank five on seven at the higher. At either bid the largest numerator occurs only on contacts ending at a station with one neighbour in the measured network. It enters no ring. The constant vector on the other numerators solves all equations. By rank every solution has equal travel times on those other lengths.

This distinction is sharp for the round-trip equations. Give every contact the same positive travel time below R/2 and each station handling equal to the difference from R/2. A small change on a longest contact can be offset at its degree-one end. If handling is common across bids, even that freedom disappears. The two sets of longest contacts are disjoint. The handling sums agree on all other contacts at each bid, with a nonempty overlap. Therefore the sums agree throughout and travel time is constant within each bid.

**A control that permits a speed.** Give a station different handling for different exits. Choose c large enough that L(i,j)/c is below R/2 on every leg. Set handling on exit i to j to R/2 − L(i,j)/c. With the endpoint offsets from the network calculation this gives exactly the same total delays. The test therefore concerns the interpretation of the clock and the ruler together. It supplies neither a physical speed nor an inertial mass.

## How much correction would one common speed require?

For a linear conversion, adjusted lengths must be sums of station values. Conversely, if L'(i,j) = Y(i) + Y(j), choose c sufficiently large and set H(i) = R/2 − 2Y(i)/c. This solves every round-trip equation with positive handling. It also reproduces the single-intake delays with a change of endpoint offsets. On each receipt from p at i subtract Y(i)/c from its original offset. This cancels the extra (Y(j) − Y(i))/c in the passage to j.

For a loop with alternating length sums A and B the maximum fractional change must reach at least |A − B|/(A + B). At six grants the numerators (13, 10, 12, 12, 13, 12) certify the lower bound. At twelve it takes a longer loop for the quoted precision. Its numerators are (24, 25, 22, 24, 23, 24, 20, 22, 22, 23).

For an upper bound give the two lanes opposite signs and write X(i) = Y(i) on even registers and X(j) = −Y(j) on odd ones. At error ε require

    (1 − ε)L(i,j) ≤ X(i) − X(j) ≤ (1 + ε)L(i,j).

The [checker](weighed_ruler_read.py) constructs X and verifies both inequalities on every edge. It removes the common divisor √(3n), bounds each remaining square root by integers in trillionths and rounds the permitted interval inward. For the lower bound it rounds in the opposite direction.

## 1 · Replay

The [acquisition](weighed_ruler.py) uses the paid B sale, the parked version of the original setup and ordinary free service. Widths 16 and 18 agree with opposite enumerations. It checks every active door against the full chart. The reader matches ordinals on each working contact, checks balances and cyclic issue order and computes all lengths from signed books.

Run `python -IBS weighed_time.py` for the clock and `python -IBS weighed_ruler_read.py` for the comparisons. Reacquire with `python -IB weighed_ruler.py` in the native environment.

[Purchase archive](weighed_ruler.json.gz) SHA-256 `68c01fe0c790867337614299e0de5aeff1204e9a86534acea4a9537c72ca69e8`.
