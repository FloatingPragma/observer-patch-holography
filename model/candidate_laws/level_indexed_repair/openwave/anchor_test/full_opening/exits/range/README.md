# Two reflected payments cost the same as the third receipts

**2a and 2b · OW-02/04.** At [opening 1744](../TWO.md), the price transfers to either of two new jobs on the free release at 26. Each asks for an immediate reply on a specified contact. The same flight rules out a common elapsed calendar that makes each of three observers' receipt gaps nearly constant, even with a different tick length per observer.

[Signed books](../two.json.gz) · [Replay](read.py) · [Clearance argument](../README.md#why-these-are-the-minimum-prices)

## What came back?

Keep the preparation at 34, 37, both or neither. Release the pulse at 26 after bids clear. Ask separately for **37 → 26 → 37** or **16 → 19 → 16**. The middle observer must answer the receipt with its next issue. Check the reply at the original payer. Each job gives minimum extra bids **2, 1, 1, 0** in the order neither, 34, 37, both. This is a retrospective comparison.

* With neither site or only 37 prepared, the pulse arrives at 34 and goes to collection. With only 34 prepared it continues through the first two receipts at 13 to 37, then goes to collection. With both prepared the same prefix reaches 37. Its next payment goes to 26. At credit 80, 26 pays 37 back. At credit 56, 37 has its answer. Later, at credit 95, 16 pays 19 and receives the reply at 96.
* Neither duplicate preparation gives either echo during the probe. For every one-grant bid from the blank, even counting **all** transfers during bidding and the probe, both 37 → 26 and 19 → 16 are absent. Fixed-budget clearance makes these missing directed counts independent of payment order. Bidding at the missing sites suffices. One two-grant bid can buy both answers and the [two earlier listener readings](../TWO.md) together.
* These are different tests. Starting from the measured doors and clearing after each grant, the routing rule gives 741 unordered two-grant bids including repeats. Twenty reach both echoes and 35 reach both original third receipts. Only eight reach all four. This enumeration is a deduction from the law.

## How much can a receipt clock drift?

Follow each issue to the matching receipt in the joint flight. One surplus moves at a time. The table uses positions along that chain **only for order**. Every entry denotes a receipt. No service duration enters.

| Observer | Local credits | Positions on the payment chain |
|---|---|---|
| 25 | 78–82 | 1, 3, 105, 109, 111 |
| 26 | 79–82 | 4, 66, 104, 112 |
| 4 | 97–100 | 6, 22, 24, 114 |
| 13 | 94–96 | 55, 61, 75 |
| 37 | 55–56 | 65, 67 |
| 16 | 94–96 | 88, 96, 98 |

Assign any strictly increasing elapsed dates along this chain. Let $x,y,z$ be the three gaps of 26. Let $D$ be the largest, over 4, 25 and 26, of that observer's longest gap divided by its shortest. The first two gaps of 4 fit strictly inside $x$. Its last gap contains $y+z$. At 25 the last two gaps fit inside $z$, and a previous gap contains $x+y$. Thus

$$Dx>2(y+z),\qquad Dz>2(x+y).$$

Since $Dy\ge\max(x,z)$, addition gives $D>2+2/D$. **At least one clock needs a longest-to-shortest gap ratio above $1+\sqrt3$**. This permits arbitrary positive delays, independent origins and separate changes of unit. It bounds the use of these three receipt counters as clocks on this flight.

The constant is sharp for these three sets of readings. Put $r=1+\sqrt3$. Set 26's dates to $0,r,r+1,2r+1$. With $h=r/2-\epsilon$, set 4's dates to $\epsilon,\epsilon+h,r-\epsilon,2r+1+\epsilon$ and 25's to $-\epsilon-h,-\epsilon,r+1+\epsilon,r+1+\epsilon+h,2r+1-\epsilon$. For small positive $\epsilon$ the order holds and all other readings can be inserted strictly between or beyond them. The ratios approach $r$. The checker gives a rational example below 2.732051.

## What would fix a range?

The echo at 37 lies inside the last gap of 13, and the echo at 16 lies inside the middle gap of 26. Under stationary separation and a signal speed limit $c$, the 37–26 range must be less than $c$ times half that 13 gap. The 16–19 range must be less than $c$ times half that 26 gap. These are inequalities in a shared elapsed calibration. No positive lower range follows from a round trip with unrestricted handling.

There is a direct test for a fixed directed passage model. Time 26's two sends to 25 on this probe, from issue until the reply. Both routes include 26 → 25 → 8 → 25 → 26. The second inserts 25 → 32 → 21 → 32 → 25. Fixed directed flight and fixed handling per arriving link imply a strictly longer second echo. A wait depending on the turn at 25 can reverse the comparison. An independent clock resolving those two issue-to-return intervals would test this assumption. The work price sets neither duration.

Run `python3 -IBS read.py` here.
