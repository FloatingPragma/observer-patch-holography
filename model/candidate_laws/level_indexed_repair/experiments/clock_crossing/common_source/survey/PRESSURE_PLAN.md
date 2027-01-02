# Which counter changes first as supply falls?

**Level-indexed repair v0.1 · 1, 2a and 2b · Complete Level 0.** The final law remains open. This test follows the [three purchases](PLAN.md) and uses the same [forecast](forecast.json.xz). The first two gave the predicted issue intervals. The thin purchase preserved the contrasts of the second, yet some issue gaps grew and some shrank. The following two intermediate doses have not been collected.

Repeat the four settings through the combined calibration. From the same cleared calibration on each, start two branches. Grant $3+p(3-r_u)$ to each worker $u$ with inferred working degree $r_u$, once with $p=7$ and once with $p=6$. In addition to [the six pairs](WITHHELD.md), register 10 and 33. Use 32 and 11 if 32 issues first, 33 and 10 otherwise, to catch the five-link change directly. Whichever side starts, check both registrations. Use both work orders. Count readings only after the local cut.

### Prediction from the operator, before any new payment

All turn totals should be the thin totals plus $p$. All pairwise differences in those totals should remain unchanged. Let $j=1,2,3$ indicate the sender's mark at credit $jr_u$. Again take the first arrival and first report back. This time test two clocks. Count issues as before. Independently count the receipt groups crossed on the sender's own book. Consecutive receipts stay together until an issue separates them. Neither measurement uses the computed distance.

For all 4,218 comparisons on each setting and dose, the reply should be exactly $d$ groups later. The issue gap should be $3d$, **less** the following number only for a sender of degree two whose first entry on this purchase is an issue.

$$
\max(0,j+d-p-1).
$$

Thus with $p=7$, nine comparisons should lose one issue each. With $p=6$, 36 should lose one and nine should lose two. For example, the third mark for the specified five-link change should return five groups later at both doses, with 15 issues on the first and 14 on the second. Its opposite direction should give 15 each time.

### What can break it

These predictions use a bound from the static operator. After $k$ opportunities on a lane, the cumulative issues of a worker are at least the smaller of its previous bound plus three and its grant plus the sum of the integer thirds of its neighbours' latest bounds. Start the bounds at zero and use either order of the lanes. Equality with $3k$ certifies complete service through that point. On this graph the bound leaves a shortest path out and a shortest path back with every required payment guaranteed even when the sender falls short later. It also guarantees a nonempty group at each relevant reception. We predict complete service through nine opportunities except at degree-two workers on the starting side. They should have two issues per opportunity after the first $p+1$.

Test this rule also on the existing thin control. Count separately how often it guarantees the original $3d$ without inspecting which lane starts. The predicted subset is 1,560 of 4,218 for either seed. We explored the thin data before this calculation. Its score is a check of the theorem, not a fresh prediction.

A physical interpretation would need an independent choice of clock and signal. In particular a pairwise change of counter ratio by itself supplies no proof of a change in proper time.
