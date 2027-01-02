# Five first turns test a proposed work clock

**2a and 2b · OW-02 and OW-03.** Could refitting local delays give twice the frequency for two saved bids? Five of the [free trials](FREE.md) contradict this reading. Even arbitrary positive real delays fail in the class below. We selected this short comparison after examining the trials.

## What the listeners measure

Use the fifth [24-grant sequence](short_meter.py). Every first turn follows exactly the same path from the first issue by 8 to the fourth.

```text
8 → 25 → 8 → 7 → 2 → 7 → 8 → 5 → 8    then 8 issues to 25 again
```

The separate job before the launch requires three receipts each at 13 and 16. Blank costs two bids. On A, bidding at 20 raises (2,3) to (4,3). The other four already succeed.

| Trial | Initial grants | Bare receipts at 13 and 16 | Bids saved | Coefficient |
|---|---|---|---:|---:|
| A | 19, 20 | 2, 3 | 1 | −2 |
| B | 19, 20, 33 | 4, 3 | 2 | 1 |
| C | 20, 29, 33 | 4, 3 | 2 | 1 |
| D | 20, 30, 33 | 4, 3 | 2 | −1 |
| E | 30, 33, 33 | 3, 3 | 2 | 2 |

## What can affect a delay?

For each of the eight intervals from one issue to the next, allow any fixed positive cost depending on

- the sender, receiver and the receiver's next destination,
- the receiver's entire ordered list of incoming payers, outgoing destinations and local grants from the start of the final 24-grant sequence through the current receipt,
- a mark for the start of free flight, even if supplied to all workers.

This includes a fixed directed flight time plus handling depending jointly on the incoming and outgoing contacts and local history. Require these costs to add in a common unit. Earlier histories, absolute credit numbers, relayed reports and a sender's separate information beyond the contact can distinguish other models. They are outside this test.

Group identical inputs to the cost rule and add the coefficients in the table. [The checker](free.py) reconstructs the entries, verifies their signed books and performs the cancellation using integers in `five`. At each of the eight positions all negative terms cancel. One positive term remains per position. Keeping the grants and changing only the order matters. On the other six settings there are still negative terms after cancellation.

Writing $T_A$ through $T_E$ for the first periods therefore gives

$$T_B+T_C+2T_E>2T_A+T_D.$$

If $T_A=U$ and the four other periods are $V$, this forces $U/V<3/2$. A twofold rate requires $U/V=2$. Even allowing relative error $e$ on every period around the targets $U$ and $U/2$, we would need $2(1+e)>2.5(1-e)$, hence **$e>1/9$**. This uses no assignment of a second and no rounding of the fitted period.

## A different question about memory

Set the price comparison aside. Ask just for equal periods on the 115 one-saving starts, across each of the six fitted orders. Permit the previous payer at the receiver in addition to the sender, receiver and next destination. One such assignment works on order three alone, another on order six alone. No single one works on both.

The [certificate](free_times.json) stores 16 rows under `obstruction`. Each names a zero-based order, a preparation, a difference and an integer weight. Difference 1 subtracts the first turn from the second. Difference 0 subtracts the first turn of (12,19) on order six from the current first turn. Equal periods would make every difference zero. After weighting and grouping by the four local inputs, 26 different positive terms remain with coefficient one and no negative terms. Allowing the **two** previous payers admits the displayed joint table on all six orders. The seventh order tests that specific table independently.

## Why fixed transfer costs alone already fail

In a single flight, cut a turn from one issue at a worker to the issue three personal issues later. Call that worker the root. Count the first three root issues and stop just before the fourth. A completed turn is a closed walk back to the root.

No directed door can be paid twice within such a turn. A first worker other than the root to attempt a fourth payment would have needed four arrivals from at most three neighbours, already repeating a door. Each visited worker's last payment leads along a tree toward the root, because the next worker must pay later unless the path is complete.

During a second complete turn the root receives from all three neighbours. Hence each of its former children must pay it. That door was the child's last door in the previous turn, so the child now has to use all three doors to reach it again. It must receive from all three neighbours too. Apply the same argument down the tree. Every previously visited worker pays all its doors in the new turn. At least one of these payments is new. Otherwise the first turn would already have been closed under all neighbours, including a path to collection.

Thus the second directed transfer multiset strictly contains the first. This explains the strict increase for any fixed positive costs per transfer. It also covers separable handling costs depending additively on the incoming and outgoing contact, since the first and next root issue use the same door. The checker verifies the inclusion directly on all 260 selected starts. Only the stronger comparison above addresses joint handling and recent memory.

All conclusions concern this proposed identification of period and work. A different choice of physical phase, a different energy measurement or a clock using additional information requires its own transfer test.
