# How much information was missing from W’s timing comparison?

**2a and 2b · A conditional lower bound.** If one uses the [proposed clock](../BATCH.md) at N with a period of eight and a consecutive receipt price of two, the 16 possible places to exchange the order require **16 bits** of information at W to distinguish the allowed span ratios. Registering W and N delivers all sixteen distinctions. This checks the communication premise. It does not select those prices.

## What the payments bound

The original long command list contains sixteen occurrences of WP at the same starting setting. Within each one, [advancing the P grant](../BATCH.md) interchanges two adjacent entries at N. It leaves the holdings, doors, final receipt counts and every other operation word fixed. It shifts **one** N credit delivered to W up by one. At the next N payment to W the delivered credit agrees again. Each local replacement is legal independently because at its end the two grants have cleared to the same buyers and all active hands and stocks agree. The passive record of delivered credits does not steer payments. Thus all 65,536 subsets are allowed by this mounted procedure. The native trials test five subsets on each long mounting. The remaining cases follow by composition.

A W receipt can be enclosed by an issue at N and its return to N, using the two signed contacts and W's order. Suppose N first issued g times since its last receipt, the last of these issues went to W and W paid straight back. If the corresponding return ends an ordinary period, the W receipt lies strictly within 8−g units before the N return. This makes no assumption of equal travel times.

The [checker](enclosures.py) finds a pair of such returns around each of the sixteen potential changes. All but two returns follow seven issues. The two ending at N receipts 19,637 and 20,211 follow five. Each selected span contains precisely one potential change, with the same enclosing payments in either order. Use a further W span inside N returns 25,661 to 32,069 as reference. That span contains no change. Its duration in this comparison is strictly between 51,263 and 51,265.

For a selected pair let D be its difference in N receipt counts and let u and v be the two enclosure widths. Let b be zero for ordinary order, one for exchanged. The two N returns are separated by 8D−6b, since a change substitutes one consecutive receipt for one ordinary period. W's corresponding duration divided by the reference duration must lie between

    (8D−6b−v) / 51265    and    (8D−6b+u) / 51263.

The rational intervals for b=0 and b=1 are disjoint at every position. The [finite check](enclosures.py) uses signed matches, the actual gaps and exact rational arithmetic. Even a fresh origin and scale in each run leave the ratios disjoint.

## What W learns

A decoder that returns compatible ratios in every case needs at least 65,536 distinguishable inputs on this family. The door-only book provides one. Even the total number of swaps fails, as swapping the odd and even positions illustrates. W's [received credit differences](DETECTION.md) tell it the positions, which suffice to choose all sixteen conditional enclosures given the calibrated pairs. Comparing the matched books establishes the brackets. A single credit stamp alone would give only a one-sided bound.

Variable waiting remains possible. The physical durations inside the brackets, their units and whether this is the right clock for W are separate questions.
