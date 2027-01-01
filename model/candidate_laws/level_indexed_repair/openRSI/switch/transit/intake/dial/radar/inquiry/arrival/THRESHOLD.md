# Can a work measurement predict two later clock readings?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** On the [two-grant preparation](SPANS.md), observer 38 can price one job on a copy. The price and the length of its journal determine which of 23 and 40 starts first and which ends first. **The amount supplied to 38 is withheld from the reader.** The preparation, service rule and ability to make a matched copy are supplied.

[First purchases](bill.json.gz) · [Wider panel](threshold.json.gz) · [Corresponding bills](meter.json.gz) · [Exact check](threshold.py)

## A worked example

At 38 let the visit after receipt $e=8+3n$ finish. Read the number $L$ of local signed entries. On a separate copy request six consecutive issues from 38, giving one unit only on a refusal and repeating that request. Record the total bill $K$. Two payments reach 21, two reach 23 and two use the collector. Do not insert these purchases into the original history.

Take $n=2$ and $L=31$. On the untouched history compare receipts 35 to 38 at 23 with receipts 12 to 13 at 40.

| Bill at 38 | Who starts first? | Who ends first? | Consequence |
|---|---|---|---|
| 5 | 23 | 40 | 23 surrounds 40 |
| 4 or 3 | 40 | 23 | 40 surrounds 23 |
| 2, 1 or 0 | 40 | 40 | The two orders alone do not rank the durations |

The middle row also predicts the [7/5 bound](SPANS.md#a-sharp-duration-bound-within-one-run) against the earlier comparison in that history. The apparatus has no way here to send the results of a purchase on another copy back to the original observers. The early event is the cut at which the test can be made.

## Why the bill works

Write $T=a+b$ for the unknown total and $\ell=L-6n$. Observer 38 starts empty. It has $e$ receipts and $L-e$ issues at the cut. Above its retained unit the available stock is $2e+T-L-1$. A refused issue requires exactly one unit. Thus

$$
K=\max(0,\ell-9-T).
$$

A positive bill determines $T$. A zero bill gives $T\ge\ell-9$. The latter threshold suffices. In particular, for $T\ge5$, $\ell=17,18,19$ according as the first grant was zero, one or at least two. The complete decision for those totals is the table above for $\ell=19$ and **23 surrounds 40** for either shorter book. In the table the same prices apply for every $n$. Use the prior comparison and bound only for $n\ge2$.

The cut can itself be recognized as belonging to this domain by $\ell-9-K\ge5$. The next receipt at 38 is then in the recorded past of both starts. In **378** distinct preparations there (216 different sets of eight signed books), 23 surrounds 40 in 188, 40 surrounds 23 in 118, and 40 starts and finishes first in 72. If the inferred total is below five, the timing of the cut no longer guarantees an advance test. The other 56 comparisons are retrospective. At totals 0 and 4, 23 surrounds 40. At 1, 40 surrounds 23. At 2, 40 starts and ends first. At 3, 23 starts and ends first.

**Failed simpler prediction.** When $\ell=19$, inspect entry $23+6n$ at 38. For five units it is another receipt. For six and seven it is an issue on door 0. This correctly predicts the first boundary. From eight units on it remains an issue but the second boundary changes. The prefix alone misses that change. A local bill separates it. This does not prove the bill is the only possible detector.

## What can 23 tell without the purchase?

In the same domain of at least five units, keep the grant notices and purchases hidden. At each fixed position, pool every signed entry in the causal past of either start, **including the starts themselves**. With at least two early and at least six total, these prefixes agree across totals, even with the matched contacts and the eight carried credit maxima. Yet six and eight units give different end orders. The [checker](threshold.py) follows both starts backwards to verify what that comparison contains.

One more receipt at 23 suffices. Both end events still lie ahead by recorded paths. In the ambiguous cases that receipt is the very next entry. Read the payers on receipts $s$ and $s+1$, with $s=23+6n$.

| Payers at 23 | Prediction for the ends |
|---|---|
| 40 then 10 | 23 ends first |
| 40 then 38 | 40 ends first |
| 10 then 40, or 38 then 10 | 40 ends first |

This second test uses a single original journal and no clock conversion. It is retrospective as a rule found in the books. It depends on the preparation. For a total of three in any tested split, 10 then 40 instead precedes 23 ending first.

## Finite reduction

The comparisons extend to any nonnegative integer split under the same rule, with adequate capacity and sponsor funding throughout the stated window. The following are checks on the repair operations. Their indices never serve as elapsed time.

1. In the unperturbed opening, 38 first reaches $7+3n$ at half-service $22+8n$ for $n=0,1,2$. At the latter two cuts the hands and non-sponsor stocks agree. Each sponsor has spent ten net units more. In order 19, 8, 21, 38, 23, 10, 3, 40, the eight credits and every row of carried credits advance by $(2,6,3,3,6,3,3,2)$. The [recurrence check](spans.py) compares all components and the signed books. Every issue uses only the current hand and available stock. The sponsors remain able to pay three. Taking maxima commutes with this translation. Thus each further eight half-services before intervention repeats the same change. Case zero is checked separately.
2. At the first cut 38 has one spare unit. It pays $1+\min(a,2)$ times. With $a\ge2$ the second receipt threshold follows two half-services after the first. Hence there is no further opportunity to spend the excess before adding $b$. For fixed $T$ all such splits give the same continuation. With $a=0,1$ the second threshold is four half-services later. The checker follows each of these cases separately. After the second grant, $T+1-\min(a,2)$ units are available above the retained unit.
3. Replay representatives at $n=0,1$ up to both ends, reached by half-service $37+8n$. Check the signed prefixes, every carried maximum and the response for totals 0 through 14. At 14 all remaining visits of 38 after the second grant through those ends issue three times. More funds cannot alter a single issue there or make a zero bill smaller. Induction along these visits covers larger totals. This is a statement about the specified contacts up to the comparison, without any assertion of identical later histories.

## Reproduction and limits

Run `python3 -IBS threshold.py`. With model dependencies, `python3 -IB bill_native.py` and `python3 -IB threshold_native.py` compare both traversals with the archives. The first uses all splits of five through seven at ten positions (210). The second uses first grants 0, 1, 2 or the whole total where applicable, totals 0 through 14, 24 and 65 at positions 0, 1, 3 and 17 (248). Their 24 overlapping preparations agree exactly. The six-unit comparisons guided the five- and seven-unit tests. The high-dose ordering was discovered in the wider panel before those bills were taken.

The experiment links one observer's local work capacity to the order of two other observers' records. Constant transfer with variable service remains possible on the [six-unit comparisons](SPANS.md#could-ordinary-service-account-for-the-reversal). No independent source energy or gravitational range has been identified.
