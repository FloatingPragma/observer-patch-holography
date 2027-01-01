# A reply can appear earlier without leaving earlier

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Observer 8 can first learn a reply four, five or six receipts after the question. The first payment carrying that reply onward leaves at **six** in every case. Observer 23 sees the same pattern on the other side.

[Original questions](RETURN.md) · [Single-receiver changes](order_native.py) · [Records](orders.json.gz) · [Exact check](orders.py) · [General dispatch bound](LEDGER.md)

## Change only the receiving order

Start from each of the 40 unpulsed trials in the original comparison. At 8 or 23 use all six orders of the three payers, leaving everyone else's priority alone. Forty orders reproduce the baseline and 200 change it. Register the returning sponsor with each of the three payers and the relay with the payer at the returning sponsor, on four copies. Both traversals agree. Match payments by directed door and ordinal. The compressed record stores the original trial index, new order, receiver book and eight report lists. All seven other signed books agree with their originals.

When the returning sponsor first reports relay credit $k$ at its own credit $j$, follow that precise reply. The figures below are the predictions tested on the changed orders. The first price is the grant cost of the first three-issue job on a copy in the [work test](README.md). All three payers deliver to the relay in the interval $k+4$ through $k+6$ in their installed order.

| Relay | Returning sponsor | Payer bringing $j$ at price one, $j-1$ at price two | Payer bringing $j$ at both prices | Local sponsor bringing $j-2$ |
|---|---|---|---|---|
| 8 | 40 | 3 | 21 | 19 |
| 23 | 19 | 38 | 10 | 40 |

The first exact return is the first payer carrying $j$. The next issue is through door 0, thirteen entries after the receipt for $k$. It brings $j$ to the local sponsor for the first time. Each matched set keeps the same question, original dispatch, reply issue, onward issue and receiving sponsor credit. The latter equals $\lfloor(k+6)/3\rfloor$ here. The [ledger](LEDGER.md) explains this additional check. There were $k+3$ earlier issues and the next door is 0.

| First price | First at +4 | First at +5 | First at +6 | Onward at +6 |
|---|---:|---:|---:|---:|
| One | 3,040 | 1,520 | 0 | 4,560 |
| Two | 1,520 | 1,520 | 1,520 | 4,560 |

There are 38 completed questions per trial. The 12 unfinished pairs of the original comparison remain unfinished. The totals count repeated comparisons, including baseline orders. At price one, both routes carry copies of the very same sponsor payment. The fork issues on the price-sensitive arm first. In half of those 4,560 returns the later dispatch gets entered first. In any strictly ordered timing description with comparable durations, the first arm then takes longer from fork to entry by the **sum** of the local issue gap and the local receipt gap. If travel after the fork totals the same on both paths, intermediate service including intake must account for the difference. This within-trial comparison requires no alignment across runs.

## Does doubling the opposite span survive?

Repeat the [two-deposit experiment](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/ORDERS.md) reversing priority at 8 alone on its 160 positive trials. Keep the same original payments. The two-chain formula gives $2X+Y=6d$ for a common delay $d$ and opposite issue spans equal to minus twice the adjacent spans. The contribution subtracted at 8 is $2(s-r)+(t-r)$, using the dates of the narrow and wide receipts $s,t$ and the direct receipt $r$ from 19.

In the first trial their credit numbers $(r,s,t)$ change from $(1,55,52)$ to $(1,57,53)$. The next issues remain at entries $(2,112,105)$. On every first comparison and all 80 repeats, the reference credit stays put and both other credits shift in the same direction. **Any one strictly increasing date function of credit number at 8 changes the weighted sum.** Keeping all other local intervals fixed, one cannot retain that function, the same $d$ and doubled spans together. With equally spaced receipts, 40 of the 80 repeats even give different shifts on the two selections within a trial, four ticks versus three in magnitude. A different common delay per priority cannot absorb both.

This leaves the conditional formula intact. Dating the first onward payment instead changes the equation. The local waits from receipt to issue must be included with their respective weights. [Reversal records](flip.json.gz) · [Reversal replay](flip.py)

Run `python3 -IBS orders.py` and `python3 -IBS flip.py` here. With model dependencies `python3 -IB order_native.py` and `python3 -IB flip.py --native` check the stored results in both traversals.
