# Can a second receiver read the sum of the same two trips?

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
Remove the grant at the receiver's first credit. Use ordinary
openings. The [balance experiment](BALANCE_PLAN.md) suggests a
test with two named receivers. The final law remains open.

## Preparation

Seed 1477, placement zero. Start every worker with one unit except
the selected receiver, which starts with two units for the serial
control or three for the comparison. Change only the initial doors
below. No external payment or service cut changes a live run.

| Setting | Initial doors in menu order |
|---|---|
| $i=-1,0,1$ | 4378 takes 2, 1, 0 |
| $j=-1,0,1$ | (4455, 4450) take (0,0), (2,0), (2,2) |
| $k=-2,-1,0,1,2$ | (4425, 4527, 4514) take (1,1,0), (1,0,0), (0,0,0), (2,0,0), (2,0,2) |

For 4452 vary i and j at k zero. For 4468 vary all three. Check
both priorities and both traversal orders to settlement. The
opening recurrence selected the sites and predicted the paths.
The combinations are designed tests, not random samples.

## Forecast

At 4452 predict trips X and Y with $8+2i$ and $8+2j$ payments,
ending from 4363 and 4455. At 4468 predict a reference with
$34+2k$ payments ending from 4427. Its other trip should visit
4452 after four payments, take X and Y in succession, then make
14 more payments and end from 4471. Match the entire two trips
by signed postings, including 4452's receipts on the 4468 run.

At the selected receiver read four postings. After two issues,
a receipt followed by an issue names the earlier return. Two
receipts indicate balance. Reversing intake priority should
change their order only at balance. Predict the sign of **first
trip minus second trip** as the sign of $i-j$ at 4452 and
$k-i-j$ at 4468. Keep all losses and disagreements.

## Calibrate without route lengths

Ask for a common additive description of these comparison
outcomes. Use the three inner balances and the sign at $(1,0)$.
Use only these six predicted outer balances, in $(i,j,k)$ order.

```text
(-1,-1,-2) (-1,0,-1) (0,0,0) (-1,1,0) (1,0,1) (1,1,2)
```

Derive what the remaining five inner and 39 outer windows must
show. Test whether any single receiver can supply the same
scale on its own. Distinguish the comparison scale from credits,
propagation delays and independently measured proper time.
