# Can the two receipt clocks keep a constant rate against each other?

**Three reports exclude it.** Observer A at 123592 and observer B at 123599 each count incoming payments. In each of 36 preparations of [level-indexed repair v0.1](../../../SPEC.md), no choice of origin and positive constant rate for each count can respect the reported order. The conclusion needs no bound on travel time or on delays at a station.

This is a test of the two raw receipt counts. A varying relative rate, a different local instrument and a conversion based on the received traffic all remain possible. No proper time, gravitational cause or final law follows.

[Original comparison](PREFIX.md) · [Native replay](prefix_run.py) · [24 openings](stamps.json.gz) · [12 controls](stamps_controls.json.gz) · [Calculation](rates.py) · [Tests](../../../test_reader_exchange.py)

[Predicting the other reader's clock](PAIR_TIME.md) uses the credit reports themselves. [Including all three neighbours](NEARBY.md) tests whether that choice of clock transfers to other readers.

## 2a · What the readers compare

Use the [paired reader preparation](EXCHANGE.md) on seed 86068. Each reader advances its own credit by one on receipt. Every payment carries the greatest credit of each reader that the payer has learned. The [service rule](../../../service.c) takes the larger mark at delivery. Induction on the payments gives the following implication. If A has learned mark \(j>0\) of B by receipt \(i\), then B's receipt \(j\) precedes A's receipt \(i\) along a chain of local entries and payments. A zero mark gives no common origin.

The [prefix replay](prefix_run.py) saves these marks during a window on Level 202 and runs the two finite interiors to settlement. The two traversals agree. The window lies inside the [certified contact region](joint_sphere.py). No service number enters the comparison. The first 12 settings run at both reader priorities. Twelve additional controls use the original priority. The selection of three reports was retrospective.

| Receipt | Learned from the other reader | Consequence in every opening |
| --- | ---: | --- |
| A number 3 | 3 | \(B_3<A_3\) |
| B number 63 | 56 | \(A_{56}<B_{63}\) |
| A number 90 | 102 in 22 openings and 103 in 14 | \(B_{102}<A_{90}\) |

## 2b · The rate obstruction

Try assigning \(B_j=j\) and \(A_i=s+ri\) with \(r>0\). This only chooses units and an origin for the proposed comparison. Subtract the first report from the second and the second from the third. The same \(r\) must satisfy

\[
 53r<60,\qquad 34r>39 .
\]

But \(60/53<39/34\). Even allowing equality at delivery would fail. Each opening fails individually, including if its conversion is selected after reading all the marks. There is no assumption of a common rate across preparations.

Allow either count to depart from its proposed straight line by at most \(E_A,E_B\) respectively, measured in nominal B periods. Write \(E=E_A+E_B\). Each report can relax by at most \(E\). Thus \(53r<60+2E\) and \(34r>39-2E\), requiring \(E>9/58\). The error here is an accumulated displacement of a reading from the line. It is not a fractional error per payment.

### How strong is the exclusion using all 90 receipts?

For A receipt \(i\), let \(L_i\) be its B mark and \(H_i\) the first B receipt reporting at least \(i\). Omit the lower inequality when \(L_i=0\). Every upper witness exists in the saved window. Compatibility requires

\[
 L_i-E<s+ri<H_i+E.
\]

For each positive gap \(p\) form \(l_p=\max_i (L_{i+p}-H_i)\). For \(q>0\) form \(u_q=\min_i (H_{i+q}-L_i)\). Use only pairs with a positive lower witness. Then \(pr>l_p-2E\) and \(qr<u_q+2E\). Eliminating the rate gives

\[
 E>\max_{p,q}\frac{q l_p-p u_q}{2(p+q)} .
\]

The [checker](rates.py) finds a maximizing pair and verifies a positive rate and a phase satisfying every closed inequality at that limit. This proves sharpness for the two sequences of marks. To see sufficiency with any larger allowance, leave B exact and clip the limiting line to each closed bracket. The result is nondecreasing because both bracket ends are nondecreasing. Mix in an arbitrarily small proportion of a strictly increasing sequence inside the open brackets. Such a sequence exists by choosing in order, always above the previous choice and below the current upper bound. This gives strict order and fits inside the larger allowance assigned to A. This construction places no bounds on travel or handling, and says nothing about a prescribed split of the error between the readers.

Across the 36 openings the limits range from \(41/170\) to \(81/34\) B periods. On the original pair of openings with matching [payment prefixes](PREFIX.md), the limits are \(24/11\) and \(40/19\). For the first opening alone the three A receipts 1, 33 and 89 suffice. The lower reports at 1 and 89 are 3 and 103. The upper witness at 33 is B receipt 35. Hence \(32r<32+2E\) and \(56r>68-2E\). At the closed limit \(r=25/22\) and \(s=-7/22\) satisfy all 90 brackets.

### Why checking longer blocks separately can mislead

Count B receipts before A's receipts 9, 36, 63 and 90 in an ordering consistent with the two sets of marks. The first opening allows respectively 9, 40, 71 to 72 and 103 to 105. The three successive blocks of 27 A receipts separately allow 31, 31 to 32 and 31 to 34 B receipts. All three ranges contain 31. Yet their sum is at least \(103-9=94\), while \(3\cdot31=93\). The shared cuts matter.

For a cut at \(i\), the possible counts are \(L_i\) through \(H_i-1\), including zero if no B receipt is known. Carry the last count and the shortest and longest block so far. Extend with every nondecreasing count at the next cut. This enumerates the possible spreads exactly for those marks. Each such assignment extends to the intervening cuts by monotonicity of the bounds. Merging the two ordered lists at those counts respects all reported comparisons.

| Block length in A receipts, from 9 to 90 | Smallest possible longest minus shortest block in B receipts | Openings at each value |
| ---: | --- | --- |
| 9 | 1, 3, 4, 5 | 12, 3, 16, 5 |
| 27 | 0, 1, 2 | 24, 9, 3 |

Equal longer blocks are compatible with 24 openings. All 12 reversed cases admit both equality and a spread of 11. Agreement to one tick is therefore unestablished. Choosing an ordering compatible with the marks is a calculation on those records. Neither reader has observed a remote clock between messages.

Run `python -IBS rates.py` here. For fresh records use the two reader replays described in [the exchange](EXCHANGE.md#replay).
