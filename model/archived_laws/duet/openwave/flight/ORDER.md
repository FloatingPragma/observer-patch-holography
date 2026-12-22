# A payment with no agreed order against cancellation

**Home 7 receives five units at its third ready tick.** All twenty
homes can compare their complete lists and still cannot say whether
this happened before or after the pair cancelled at 18–13.

[Native replay](order.py) · [Receipt](order.json) · [Classification](balance.py)

## 2a · Two executions of the same local records

On [Duet L0](../../SPEC.md) start a double at 0, vacancy at 13,
singles elsewhere, blank edges and 17 halves at every home. Prepare
$(e_0+e_3)/\sqrt2$ at 0 and $e_4$ elsewhere. Select both ready on
each transfer 0→4→7→16→6→0→1→2→9→18, with work 3 and tag 4 at each
new single. Cancel with 13 on setting 1, taking one positive terminal
branch. Include one all-ready question on face 11 with 7 as payee.

* In the first execution the face pays immediately after 0→1.
* In the second it pays immediately after cancellation.

The face uses 0, 4, 6, 7 and 16. All contacts it changes order
with involve only 1, 2, 9, 18 and 13. Each home retains the same
settings, local answers, before and after readings and references to
participants' preceding questions. Each specified sequence has
probability about $2.46\times10^{-28}$. This is a finite control.

## 2b · Which balance survives?

Every crossing meets a blank edge. The phase index and partner
movement bill are both zero. The [balance identity](Balance.lean)
gives $K=9+1=10$. Immediately after cancellation in each execution,

| Face placement | Squared edge sum | Already paid | Sum |
| --- | ---: | ---: | ---: |
| First | 5 | 5 | 10 |
| Second | 10 | 0 | 10 |

The two cuts are replay diagnostics. Both finish on the same five
edges 0–1–2–9–18–13, with stable faces and five units paid.
The agreed split is zero in the causal past of cancellation, five
incomparable and zero in its causal future. Calling all five a
future signal would assign an order absent from the records.

Run from the repository root with
~~~sh
python -m model.candidate_laws.duet.openwave.flight.order
~~~
