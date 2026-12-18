# Do signed load differences prefer slower hands?

**1 and 2a · Test protocol on the eight existing Counter records.** Compare the sign of a load relative to one on a contact where exactly one endpoint has such a difference. Read where the difference ends. Count every opportunity, including the last write. On a contact with two like differences the records lose identity. On an opposite pair both differences vanish. Keep both counts. No individual tag continues through an ambiguous comparison.

Take the sum of the three preceding counter values at each home. Higher sum means a smaller increment of the programmed hand. Use all unequal settings. Forecast a half probability of ending at the slower home, against a model giving that event probability 0.55 and the opposite model at 0.45. Keep all ties in the motion test but exclude them from this directional comparison. Use a stopped likelihood interval for the common conditional probability. Compare a one-write prediction of all signed differences from averaging on each scheduled contact with the unchanged opening of that write, in squared error. These are retrospective checks of the existing records.

## What the observers see

[Reader](motion.py) · [Every active write and both deliveries](motion.json) · [Gate enumeration](test_motion.py)

The same no-launch receivers as in the [signed source experiment](SOURCE.md) read 117,240 contacts in 290 active writes across the eight settlements. There are 11,821 contacts with exactly one signed difference. It changes homes 5,900 times, including 2,420 of 4,812 vacancies. There are also 423 same-sign contacts, 207 opposite pairs and 104,789 contacts between two singles. A comparison between two like differences cannot decide which one left by which route.

* Of 5,385 unequal hand comparisons, the slower home ends with the difference **2,708 times**, or 50.29%. The fair predictor gains 23.95 nats against 55% and 30.17 against 45%. The 95% interval below is 47.73–52.85% for a common conditional probability.
* The 95% interval for the probability of changing homes is 48.14–51.69%. The two intervals are separate.
* For complete writes the sum of squared prediction errors over homes and writes is **3,164.17** from contact averaging and **7,170** from leaving every previous load fixed. These are forecasts issued from each previous load report. No endpoint or later survival is used to select a forecast.

## Exact implication and its limit

Let v be the vector of observed deviations from a single unit. A service between i and j replaces the conditional expectation of both entries by their average. This holds for every opening pair, including opposite signs. The difference between the simultaneous reports is independent of the common signal. The permitted phase, drift and counter changes cannot change which home receives the unit when the same fresh contrasts and appointments are used. Inductively the entire distribution of load trajectories and the load stop is invariant to these changes. This intervention result concerns the load projection with a fixed comparator, contrast distribution, order and consent rule. The [meter response to loads](SOURCE.md) can still be large.

For a complete active write let P be the product of the pair-averaging matrices in service order. Its conditional prediction is Pv by iterated expectation. There is no stop inside a write. For each step of the predicted vector w the squared norm decreases by (wᵢ−wⱼ)²/2. A full product contracts strictly off the constant subspace. Equality would require zero difference at every contact, hence no change at any step and equality on every edge of a connected graph. A finite-dimensional restriction to mean-zero inputs consequently has operator norm less than one. This rules out a persistent nonconstant undamped mode of this **linear mean map**. The actual squared norm of v loses two only per opposite pair. Surviving charges need not follow the mean. Conditioning on surviving several writes would change the prediction.

For each binary comparison let n count qualifying opportunities and k successes. The slower endpoint is determined by previous rates. Whether a contact is solitary is known before its own independent comparison contrast is used, including within the current write. Under a constant conditional success probability p, the likelihood ratio against p for a uniform mixture over alternative probabilities is

    B(k+1,n−k+1) / [p^k (1−p)^(n−k)].

It starts at one and is a nonnegative martingale in this sequential experiment, with unchanged value at skipped contacts. It reaches 20 with probability at most 1/20 under p. Inverting that threshold gives the quoted intervals at the actual stop, without treating the random opportunity count as fixed. This calculation assumes the specified detector and independent bookings. It does not adjust for the many exploratory questions asked of these records.

**Physical scope.** No direct drift towards a slower hand appears in this load comparison. Neither a proper-time conversion nor a free trajectory in a recovered 3D chart has been measured here. Different clock increments, a response in another observable, or a collective carrier can have different predictions. A rule changing only the common meter signal cannot cause this load drift through the unchanged comparator. To propose a freely identifiable particle, give the receiver another identity witness through an ambiguous contact and test it against a swap.
