# How much can the clocks disagree?

Observer 197 reads 210 equal steps. So does 774, using a different pair of inputs. **A step at 774 can last either 0.99 or 1.01 steps at 197 without changing a single recorded order.** This remains true with every working book on the sphere. The limits below concern a comparison between two local scales in one opening. They give no universal time.

Use the [local clock comparison](README.md) on level-indexed repair v0.1. The final law remains open. [Calculation from individual entries](bounds.py) · [Complete graph check](settle.py)

## 2b · Exact range from the recorded order

Date the first issues of dispatches 10 through 220 at each end. These 211 marks enclose the 110 calibration gaps and 100 later gaps. Use the repeatable lengths common to both inputs at each end. In units of one step at 197 write

\[
 A_i=i,\qquad B_j=c+bj,\qquad 0\le i,j\le210,\quad b>0.
\]

Here \(b\) is the **length** of a step at 774. Its rate in steps per unit goes the other way. The two first marks need not coincide. The unknown \(c\) absorbs both choices of origin. Require strictly increasing dates along each book and from issue to receipt of the same payment. Give other services and travel arbitrary positive durations. This is the [order of the records](../../../../../../../SPEC.md), with an extra assumption of equal local steps on just the stated windows.

| Openings with both clocks | Number | Exact open interval for \(b\) |
|---|---:|---|
| Full supply | 24 | \((29/30,30/29)\) |
| Reserve at 32 withdrawn, seed 55313 | 4 | \((29/30,30/29)\) |
| Reserve at 32 withdrawn, seed 54709 | 4 | \((202/209,30/29)\) |

At \(b=1\) every \(-4<c<3\) works in all three groups. Report no ratio on the four withdrawals that break the clock at 197.

**First calculation.** At each entry carry forward the latest mark of each clock that precedes it. A matched receipt also inherits both marks from the issue. For each \(B_j\) with latest prior \(A_i\), require \(i-bj<c\). For each \(A_r\) with latest prior \(B_s\), require \(c<r-bs\). Compare each lower limit with each upper one. This eliminates the origin using integer arithmetic.

These conditions suffice. In a finite causal order, fix dates at some events respecting every strict comparison among them. Insert one remaining event at a time between its latest dated predecessor and earliest dated successor. Either missing limit leaves that side free. Transitivity guarantees room. Thus every interior ratio has a full assignment of dates. Equality at either limiting ratio fails a strict comparison. More generally, a finite set of strict orders alone can never select an isolated positive ratio. A sufficiently small change preserves every strict inequality.

**Second calculation.** The working graph of the complete sphere has a single shortest path between the observers. It has seven contacts and alternates lanes. A collector has no outgoing payment. Both observers issue all three payments on each visit in this window. A causal path from a mark at 197 to a mark at 774 therefore needs \(j-i\ge4\). In reverse it needs \(i-j\ge3\). A longer route adds at least two contacts. These statements use the repair rule only to exclude earlier chains. They assign no elapsed time to its order of service.

Follow the earliest tickets on the shortest path. In 28 openings the extremal comparisons are

\[
 A_0\prec B_4,\qquad A_{206}\prec B_{210},\qquad
 B_0\prec A_3,\qquad B_{207}\prec A_{210}.
\]

For \(b\le1\) the second and third give \(206-210b<c<3\). They dominate every other comparison since \(j-i\ge4\) going out and \(i-j\ge3\) coming back. For \(b\ge1\) the first and fourth give \(-4b<c<210-207b\). Together they give the first interval.

In the other four cases the first return from \(B_0\) reaches \(A_4\), and \(B_1\) reaches that same mark. No path reaches \(A_3\) from \(B_0\). The upper limit for \(b\le1\) becomes \(4-b\), giving the second interval. No unarchived payment can tighten these bounds. It would have to violate the hop minimum or restore the missing earliest comparison on the unique shortest route. The two calculations agree on all 32 openings.

The same argument for a fully served route of \(h\) contacts, with the two directional minimum index advances adding to \(h\), gives
\[
  1-h/N < b < 1/(1-h/N)
\]
for \(N>h\) steps when both ends of each comparison attain those advances and no faster route exists. At seven contacts, achieving an upper error below one percent this way requires \(N>707\). This is a requirement on an uninterrupted comparison. Repeating 210 gaps with fresh origins cannot substitute for it.

## 2b · Which part of the duration belongs to travel?

Even imposing \(b=1\) leaves a second freedom. Assign successive visits at each home unit separation, putting visits on opposite lanes half a unit apart. Put each intake just before the corresponding dispatch, with all entries in order in short blocks. This provides a witness to the order. The dates are choices for the proof.

At an interior relay move all receipts a little later and all issues a little earlier. Use the same small amount \(a>0\) at every visit, less than half the smallest gap between intake and dispatch there. This keeps the order and every endpoint date. Each incident flight takes \(a\) longer. Each passage through the relay costs \(2a\) less in handling, including a passage that waits an extra visit. The extra whole visit remains measurable. The regular handling cost does not follow from these echoes.

Even a model with fixed reciprocal flight times \(f_{uv}\) and regular handling costs \(d_u\) has this freedom wherever its times are positive. Choose small \(a_u\) vanishing at the two endpoints. The replacements

\[
 f'_{uv}=f_{uv}+a_u+a_v,\qquad d'_u=d_u-2a_u
\]

preserve every route time between those endpoints. Each interior visit contributes two incident flights and one handling cost. A path and its reverse therefore leave the same ambiguity. On an even cycle an alternating sum of edge times cancels the \(a_u\) terms. This suggests comparing separate edge returns around a loop if local periods can be compared there.

## What observation would narrow the answer?

Consider two well separated outward transfers with equal index advance and no extra visit on either chain. If an independent measurement bounds the change in their remaining total delay by \(D\) in 197's units, then for launches \(n\) steps apart, \(|b-1|\le D/n\). This follows by subtracting their dates. The bound must include propagation and routine service. Inferring \(D\) from the very agreement under test would assume the conclusion. To divide a return into travel and handling would also require a comparison sensitive to one of them separately. Neither the clock ratio nor equal return counts by themselves measure proper distance, gravitational slowing or rest energy.
