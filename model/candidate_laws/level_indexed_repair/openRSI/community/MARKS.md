# Which door can W report before the next entrance?

**2a and 2b · OW-26 · [Replay](forecast.py) · [The comparison of area and entropy](CONDITIONAL.md)**

W can tell whether D last paid W from **two local receipts**. Five receipts give D's full door relative to its return door. The shorter report preserves both the conditional entropy of W's door at the census and its first derivative. Thus the [conflict between a shared entropy gain and fixed reciprocal calibration](../switch/RECIPROCITY.md) survives when the only prior report is available locally at W.

Use the [four-reader books](../../experiments/tidal_shape/reply_area/four/README.md) with one opening of 5,400 units at T. Score entrances 82 through 191 from P at A, excluding A's new receipt. The 12 books cover Level 2 and two bounded Level 202 placements, both attachments and both inlet orders. In every book a trip has finished before the next launch. W touches D, so W is either A or C. U is the other endpoint.

## W's reading on its own receipt clock

Mark each receipt with a single bit indicating whether it comes from D. Retain the most recent marks first. At every scored cut W has at least eight receipts and has already seen D return. The latest first return occurs during trip 37 and is present before entrance 38.

| Index of the most recent D mark, starting at zero | D's last payment |
|---|---|
| 0 or 1 | To W |
| 2, 3 or 4 | First exit after the return door |
| 5, 6 or 7 | Second exit after the return door |

D receives only from W. Both advance their numbered doors by one per receipt. The issue immediately following a D mark at W goes to the door after D. W pays D on the third, sixth and ninth issues counting from that mark. The ninth brings back a D mark before the trip ends. Therefore the lag at a completed cut is at most seven. The count of payments to D since the mark is the integer part of (lag + 1)/3. That is the relative door D just used.

W can maintain the report continuously without hearing A declare a cut. During a trip, a payment may still be in flight. Only at the completed cuts do we claim agreement with D's actual last payment. Matching to A's entrances is retrospective when W is C. No later message enters W's answer. Relabelling the two unseen collectors leaves W's observations unchanged. Translating the relative answer to a numbered door requires the position of D's return door in its cycle.

All eight lags occur on each tour. Testing just the two most recent marks for any return distinguishes the first row. Testing three more positions separates the last two rows. These lengths are minimal even among fixed subsets of the last eight return bits. Every history has exactly one mark. The untested positions must all give the same answer. For the binary question at most six can be omitted and for the three-way question at most three. Additional local data could change these minima.

## One bit suffices for the entropy derivative

Let $M$ be that binary answer. Count the doors W and D last used. On every measured tour the entries per 55 are

| W paid | D returned | D used first exit | D used second exit |
|---|---:|---:|---:|
| B | 5 | 5 | 5 |
| Selected exit | 8 | 8 | 8 |
| D | 0 | 8 | 8 |

Suppose a reader learns $M$ first and W's door second. The extra uncertainty removed by the second report is $H(W\mid M)$. The two exit columns coincide, so $W$ and $D$ are conditionally independent given $M$. Any deterministic grouping of D's doors that also merges a return with an exit loses information, since the conditional chance of W paying D then differs. Thus $M$ is the coarsest sufficient grouping at this point.

For any differentiable two-sided variation with this fixed support,

$$
H(W\mid M)-H(W\mid D)=I(W;D\mid M)\ge 0 .
$$

The difference is differentiable and zero at the census. Its derivative there vanishes. The columns can change at different rates. No equality of their derivatives was used. Beyond first order the two readings can differ.

Therefore the [same gain test](CONDITIONAL.md#the-one-rate-that-would-fit-this-conditional-reading) with U's ordinary door entropy still requires $55p'$ between 1.0078677 and 1.0078678 for the frequency $p$ of the two-receipt answer “return”, per unit of the shape ratio $a$. [Fixed reciprocal calibration](../switch/RECIPROCITY.md) would give $-193/16$. At least one of those conditions must fail on a changing shape under the stated exterior and work assumptions.

This is a prediction about a reader receiving only the registered reports. W already knows its own last issue from its complete local book. Counting that whole book, or [reporting receipt phases at both ends](PHASES.md), asks a different question. The law still has to select which information and which area to count. No shape derivative is measured by repeatedly sampling the reference.

## A prediction at P before A receives the payment

P records one bit per interval between successive sends to A. Did A pay P in that interval? At the next send the preceding bits are available. With the ordered doors given, P can now predict all four last doors without seeing any of the initial hands.

Build the lookup table from the chart alone. Delete quadruples with two readers pointing at each other. On this tree, the later of the two payments would force a further issue before clearing. Exactly 55 quadruples remain. Starting at each, send one unit to A, advancing the door by one before each issue. Stop at P or the collector, recording one or zero respectively. The exact enumeration gives one cycle of length 55 in every chart. The replay also starts from all 81 choices of initial hands. Every reader has actually paid after at most 7 trips for W at A and 21 trips for W at C. Hence even the oldest of the preceding 55 replies at the first scored cut belongs to the cycle. Group the quadruples by the preceding bits in that cycle. The first length with a unique answer in every group is sharp, since all 55 phases occur in each scored tour.

| W | Bits for all four doors | Bits just for D at C sites 33, 5, 138 | Ambiguous rotations out of 55 if the chart is withheld |
|---|---:|---|---:|
| A | 22 | 22, 22, 21 | 15 |
| C | 54 | 54, 54, 54 | 9 |

The last column asks for D's relative door only. At fixed attachment all three charts yield the same cyclic word of replies up to rotation. At the listed rotations they give competing answers even with an arbitrarily long periodic history. This control withholds the opening and the chart. It concerns only this binary report.

Run `python3 -IBS forecast.py` here. W's two and five marks and P's predictions each agree at all 1,320 cuts. The replay reconstructs the original records and checks trip separation before using the local reports. These are deterministic comparisons on released books. [Consecutive sends](BUYER.md) test whether changing the weights on these histories can stand for a stationary physical response.
