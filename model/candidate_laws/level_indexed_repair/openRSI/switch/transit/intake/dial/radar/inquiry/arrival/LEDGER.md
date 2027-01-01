# How long did the relay wait?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** When relay 23 first hears news of a receipt at 19, it can predict the credit at which 40 will hear that news or something newer. The same comparison works from 40 through 8 to 19. It needs the relay's own count, opening hand and the fact that the destination has just one payer.

[Exact replay](ledger.py) · [Original releases](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/README.md) · [New control](wait_native.py) · [Control books](wait.json.gz) · [Vary just the receiver](ORDERS.md)

## Predict before consulting the receiving sponsor

Write $v$ for the relay and $y$ for its local sponsor, 40 or 19. Door 0 at $v$ pays $y$. The relay starts with one unit and receives no grants. It gets at most three payments in one intake. [Service](../../../../../../../../SPEC.md) therefore pays out every extra unit at the next opportunity, leaving one. Each nonempty intake is one consecutive run of receipts. Each receipt advances the observer's clock by one. Issues leave that count unchanged.

At the first increase to a remote credit $j$, read the following from the relay's history.

* $h$ is the opening door, numbered from zero.
* $r$ is the number of receipts before this run. The relay has already issued exactly $r$ payments.
* $b$ is the rank of the new report in this run, starting at one. The clock now reads $r+b$.

The next payment to $y$ is $m=(-h-r)\bmod 3$ doors away. Its ordinal among **all** relay issues is $r+m+1$. Counting only the door-0 issues gives the first credit at $y$ that will cover $j$,

$$
1+\left\lfloor \frac{r+((h-1)\bmod 3)}{3}\right\rfloor .
$$

The floor counts payments to $y$ among the previous $r$ issues. Earlier payments cannot cover $j$. The carried maximum never decreases, so the next one does if issued. Its value can already exceed $j$.

## A bound in the relay's own ticks

The intake funding issue $r+m+1$ ends at most two credits after that issue becomes affordable. Thus at most $m+3-b\le4$ further receipts can intervene. The unpulsed eight-site panel sharpens this to **three**.

1. Each interior pair (21, 38 or 10, 3) starts settled. Neither member gets later grants. Each can receive at most twice per intake, from its partner and one relay. To pay the same door on two consecutive scheduled opportunities requires at least four issues across them, hence two full intakes. The partner must already have paid twice on consecutive opportunities. Applied to the earliest repeat in the pair this is impossible.
2. Both sponsors pay on every turn once launched, throughout the measured window. Both have started by the first possible delivery across the arms. A new remote mark must come from an interior worker. The local sponsor only knows what this relay told it. Thus the intake has at least two receipts.
3. With three receipts the dispatch occurs before another intake. With two, at most one more intake is needed. Its size is at most two since the same interior payer cannot repeat. At most three further ticks can pass from rank one.

## Test and deliberate violation

Reconstruct the worker maxima from the signed payments, matching each door and ordinal. A sponsor returning a foreign maximum to its sole payer can be ignored when computing that payer's maximum. The checker compares the forecast with the two sponsors' original registered reports and matched dispatches on all **3,240** releases. The preparation varies the four free hands, pair, priority, start and five funding choices. These are related finite comparisons.

| Further receipts at relay before dispatch | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Completed comparisons | 118,101 | 133,007 | 62,370 | 15,986 |

All **329,464** completed forecasts agree. Of these, 311,616 carry exactly $j$ and 17,848 already carry newer news. Another 1,396 forecast payments lie beyond the recorded windows. Simply rounding $(r+b)/3$ up misses 78,757 completed answers.

Start 40 first, ordinary priority, doors 00020001 in order 19, 8, 21, 38, 23, 10, 3, 40 and a single at 21. On a copy give 38 three extra units immediately after the service containing its issue 11. Both traversals reproduce the following.

| Reading | Original | Extra funding |
|---|---:|---:|
| 23 learns mark 4 from 19 via 38 | credit 14 | credit 14 |
| Next payers after that receipt | 40, 10, 40 | 40, 10, 38, 40 |
| 23 pays 40 on its 16th issue | credit 17 | credit 18 |
| 40 first learns mark 4 | credit 6 | credit 6 |

The extra payment lets 38 repeat. This attains the four-tick bound while preserving the relay's ledger prediction. A one-tick change at the relay leaves the receiving sponsor's reading unchanged. Converting that wait to a duration comparable with another observer's clock remains open.

Run `python3 -IBS ledger.py` here. With model dependencies `python3 -IB wait_native.py` repeats the control.
