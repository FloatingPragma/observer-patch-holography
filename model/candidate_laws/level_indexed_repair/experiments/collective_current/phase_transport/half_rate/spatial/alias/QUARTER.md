# Can the existing notebooks supply the quarter reading?

**2a · OW-03 and OW-30.** No individual page in the [three-reader experiment](FIT.md) can report the proposed central sign at one quarter interval for every first/opposite preparation. Two readers can compute what the fitted wave **would** predict. That calculation cannot decide whether the prediction holds.

## Keep the centre fixed

Fix the centre launch and vary only left and right. Work separately for each of the two central launches and scans. For each of the 52 workers compare all four complete local pages after the early payments. Include all recorded issues and receipts in order, recipients, payloads and lengths. The [reader](quarter.py) uses exact byte equality.

| Scan | Unchanged | Distinguishes left only | Distinguishes right only | Pairs that determine the proposed sign |
|---|---:|---:|---:|---:|
| 0 | 24 | 8 | 20 | 160 |
| 1 | 22 | 8 | 22 | 176 |

The result holds for either central launch. U (65180) is unchanged throughout all 734 or 735 entries on scan 0 and 846 or 847 on scan 1. Its payer P (65157) first distinguishes the **right** branch at entry 116 of its own book. Neither U alone nor U plus any one other book can reconstruct the proposed sign.

## Why no later entry can help on one page

On these preparations the [fitted centre sign](FIT.md#a-comparison-that-could-fail) is the product of the three first signs. With the centre fixed, switching either outer launch reverses it. For each recorded book at least one such switch leaves its entire contents unchanged. Any function of that book gives the same answer on those two launches. Under equal weighting of the four choices even a randomized answer using that book alone succeeds at most half the time.

A pair needs one left and one right reading. The first signs from 65266 and 64128 suffice once the central setting is fixed. Counting all possible pairs gives the products in the table. Their comparison reconstructs the input to a calculation. It provides no local observation between the primary and intervening marks. The [local oscillator](FIT.md) still agrees with every sampled sign.

**Limit.** This covers the archived local pages at this preparation. It says nothing against a new physical instrument. A decisive experiment needs an independently dated comparison sensitive to the central phase, with the same initial records, a control for disturbance by sampling, and no messages carrying the outer choices to the detector. Run `python3 -IBS quarter.py` here.
