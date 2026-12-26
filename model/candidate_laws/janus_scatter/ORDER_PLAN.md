# Can a remote change reverse the order of two returns?

**Janus Scatter · Analytic prediction before the settlement test.** On [Janus Interval](../janus_interval/TRANSIT.md), changing a background leaves the product difference due to a probe unchanged. Test a mixed difference and an order prediction in the contact signs of Janus Scatter. These are separate experiments on separate laws. The final law remains open.

## 1 · How the example was chosen

On the 80-home chart we enumerated single additional negative signs outside home 0, keeping those that make no negative arrival at 0 alone. We searched for a changed first return from home 0’s contact 0. We chose the first directed contact in address order that moves that return from receipt 5 to receipt 11. It is home 10, contact 1. We then calculated the joint returns with a second sign launched on home 0’s contact 1. This is a designed example. The path predictions use the [proved rotation of the signs](RETURNS.md). The full service has yet to check them on actual receipts.

Use three independently selectable negative opening second signs among positives.

| Name | Home | Contact |
| --- | ---: | ---: |
| Probe | 0 | 0 |
| Reference | 0 | 1 |
| Background | 10 | 1 |

Test all eight subsets in both the majority and fixed positive rotations. Enumerate every orientation preserving copy on the chart. Fix the image of home 0 and its first contact. The cyclic order and the matching return slot then determine the other slots and the images at neighbours. Discard inconsistent assignments. Expect 60 full maps. Use each in lexicographic order of the home and first slot image, with subsets numbered by bits 1, 2 and 4 in table order. Use seed $44210000+8i+j$ at map $i$ starting at zero and subset $j$, sharing the same draws across rotations. Check whole journals by independent replay. The copies test the service under relabelling and different draws. They are consequences of the same analytic example.

## 2a · What the observer should see

Give home 0 only the sign addressed to it on each contact at each receipt. Use no copies or hidden label. Record every negative arrival as a pair of receipt and contact. For the majority rotation expect

| Subset | Negative arrivals |
| --- | --- |
| Empty or background alone | None |
| Probe alone | (5, 2), (10, 2) |
| Reference alone, also with background | (6, 0), (12, 0) |
| Probe and reference | (5, 2), (6, 0), (10, 2) |
| Probe and background | (11, 2) |
| All three | (6, 0), (11, 2), (12, 0) |

For the fixed rotation take the union of the single rows of the three individual launches. Compare the first arrivals on contacts 2 and 0 in the two joint local launches. The earlier contact should switch only under the majority rotation. On translated charts use the corresponding home and map its readings back by the contact permutation.

Keep the reference present. At receipt 10 take the product of the three incoming signs. Across the four combinations of probe and background this product should be negative only for the probe without the background in the majority rotation. Compare also the [three-direction reading](SIGNAL.md) at the following entry in expectation. The finite bound applies to each of the four preparations. This prediction is a calculation. No inference of a mean from a single book is planned.

## 2b · What could explain the order?

Check the contacts at which the two or three negative signs meet in the delivered records. Reject a common increasing regraduation of fixed return readings if their order reverses. Keep a change of itinerary or local scattering as an alternative. No physical duration, distance or gravitational source is assumed.
