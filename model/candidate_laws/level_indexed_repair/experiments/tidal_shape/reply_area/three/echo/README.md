# One observer dates three nested returns

**2a and 2b · OPH-09 and OW-27.** On the bounded Level 202 placement, observer 8 counts receipts from one payer. This separates two journeys that both cost observer 3 one receipt. All 5,256 qualifying returns on the new preparations match the forecast. Keeping the feeder in a separate work survey gives unequal lengths for three equal increments on this clock.

[Prediction before the new placement](PLAN.md) · [Free releases and inner survey](returns.json.gz) · [Full survey prediction](LIVE.md) · [Full survey records](live.json.gz) · [Reader](read.py)

## What does P see?

Use the same induced tree as the [free feeder experiment](../FUTURE.md), on different registers chosen for their door order. P is observer 8. Its payer S is 19, then 21 on a separate opening. A, X and Y are 3, 0 and 7 respectively. Seed 1477, one resident each, S alone starts with 24,000 extra. No grants during release.

P dates each issue to A by its own cumulative receipts from S. When a payment comes back, P finishes the current block of consecutive receipts and reads the same count. Require one S receipt in each block from the last before dispatch through the return block. At an intermediate station require a single receipt immediately followed by a single issue, with neither an earlier adjacent receipt nor a later adjacent issue. Match each payment by payer, recipient and directed ordinal. This tracks a sequence of payments, without assigning a particle identity.

| Matched path | Returns per payer and priority | Marks at P | Receipts at A from dispatch to return via X |
|---|---:|---:|---:|
| P–A–P | 847 | 1 | No X dispatch |
| P–A–X–A–P | 362 | 2 | 1 |
| P–A–X–Y–X–A–P | 105 | 3 | 1 |

For each of two payers and two intake priorities, 1,960 other dispatches reach a collector and 248 encounter a mixed block. No otherwise eligible return lacks a mark. Both service traversals reproduce each book. These repetitions share data. They are deterministic checks. The sponsor pays through the whole trial interval used for each reading. The unit of this clock is a recorded receipt from S.

**Ordering control.** Read P’s count at A’s receipt itself, before finishing the block. Under ordinary priority all three readings shift down by one. Reversing priority restores the closing readings. Counting every P receipt through closing instead adds one throughout. Counting the chosen payer’s marks through closing transfers between the two priority settings and counts 1, 2, 3 as predicted.

**Earlier placements.** The reader also follows the [old depth-two releases](../busy.json.gz). On Level 2 at P = 60 through A = 37, per priority there are 827, 374 and 94 returns taking one, two and three marks. The deepest of these uses 35 in place of Y. There are 1,966 exits and 262 mixed blocks. On the old bounded 202 placement at P = 42 through A = 25 there are 1,215 direct returns in one mark, 60 in five and 32 in six, with 2,036 exits and 180 mixed blocks. The longer returns include other business at A. All timed returns take half as many marks as directed payments along the matched route. The two short nested detours require the new door order.

## Does this calibrate a flight?

In the [inner work survey](../README.md#from-two-books-to-six-predictions) the new placement gives the same six-by-six response as the old one. Now retain **all fourteen stations**. Let the free release clear and give 5,894 units to each of P, A, X and Y separately on four copies. Every earlier entry is preserved. Every door returns. One unit less breaks restoration. Subtract twice the shared response from the sum of the two self responses in the [measured turn table](LIVE.md). The resulting squared work lengths on P–A, A–X and X–Y are respectively

$$a^2=3279/5894,\qquad b^2=3541/5894,\qquad c^2=3669/5894.$$

Suppose the P marks give equal additive intervals. Include launch from the preceding close at P and reception through closing. Assume common contributions repeat across paths, each station contributes the same handling delay on every visit, and flights are symmetric with duration proportional to work length. The last assumption transfers the surveyed lengths to the free interval. Write $h_P$ for P’s combined endpoint handling and $h_A,h_X,h_Y$ for handling at the intermediate stations. Subtract successively shorter paths from longer ones. The three increments require

$$h_P+h_A+2\lambda a=h_A+h_X+2\lambda b=h_X+h_Y+2\lambda c=1.$$

Equal handling at A and Y fails for any positive flight coefficient $\lambda$. A separate measurement of the two differences would have to give

$$\frac{h_P-h_X}{h_A-h_Y}=\frac{b-a}{c-b}\simeq2.104892.$$

The three equations alone allow every $0<\lambda<1/(2c)$ with positive handling. Choose $0<h_X<1-2\lambda c$, then set $h_Y=1-2\lambda c-h_X$, $h_A=1-2\lambda b-h_X$ and $h_P=h_X+2\lambda(b-a)$. Thus the records resolve round increments on P's clock. Separating handling from flight still requires another comparison. Physical duration, optical identity, bending and gravity remain open.

Run `python3 -IBS read.py`. To reproduce the signed books with the repository environment run `python3 -IB acquire.py` followed by `python3 -IB live.py`.
