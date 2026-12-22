# Same bill, different phase at 18

22 December 2026 · Duet L0 · 2a and conditional 2b.

[Price and native check](price.py) · [Results](price.json) ·
[Phase-only decoder](rounded.py) · [All paths](rounded.json)

Hold the [8 to 1 preparation](PHASE.md) fixed except that the
positive probe at 8 now cancels with a vacancy at 18. Use the same
guided acknowledgement, the same four phase-4 tags on the writer and the same
two supplied input quadratures. Include every refusal on 3–8 and on
all probe comparisons. Observer 18 records its native 0-minus-3
contrast from every completed cancellation. This procedure is
separate from the work panel's face sweep.

## What changes when the probe crosses the writing early?

The earlier integral $I_s$ counts increasing passages as positive.
The [signed work](response.py) of a positive probe is
$S_s=-I_s$. For a path of $\ell$ moves and a total joint debit
$\Delta$ in half-units, $S_s=(\Delta-2\ell+4)/4$.
The predicted final relative rotation is $+\theta S_s$ for
$\theta=5/18$ radians. Every carrier filter commutes with the two
block phases. A link can still change a later filter via price.

For each writer sign $s$, propagate the blank phase using the
**actual** carrier and partner prices, the port sequence and the
[sum over refusals](PHASE.md#summing-every-wait). Let $B_s$ be
the resulting complex contrast without the link rotation. Apply
the integrated rotation at the last comparison. This predicts all
five tag probabilities for both launch settings. In particular,

$$
Z_s = B_s\exp(i\theta S_s).
$$

The two prices before each step and the overall debit suffice.
No charge lookup at the final detector enters. Five routes, both
writer signs and both input phases give 100 predicted tag probabilities.
Separate process tomography on the native comparator confirms them
to $10^{-11}$. The raw ratio $Z_+/Z_-$ can have a phase correction
because $B_+$ and $B_-$ differ.

## What if all prices are hidden?

For this particular writing, the only charged contacts are 0–1
and 1–2. Thus $|S|\le2$ on any simple path. Use only 18's four raw
score means to form the ratio, holding the probe sign fixed. Round
$\arg(Z_+/Z_-)/(2\theta)$ to the nearest integer. The [numerical
check](rounded.py) finds the correct $S_+$ on all 561 paths from
8 to 18. The maximum uncorrected angular discrepancy is .158363,
on 8–3–2–1–0–4–7–17–12–11–16–6–15–10–14–19–9–18. The minimum
contrast modulus is .009721. At errors up to .00025 on each
contrast component and .005 radians on $\theta$, an angular budget is

$$
.159 + 2\arcsin(\sqrt2\cdot.00025/.0097)+5(.005) < 5/18 .
$$

Four times the calibration error bounds the shift of the outer
phase hypotheses. The fifth term allows for smaller spacing.
These are required tolerances. No sample frequencies are claimed.
The all-route check uses floating arithmetic, separate from the
exact path weights. The masses in signed order $-2,-1,0,1,2$ are
115200, 153696, 4749888, 119136, 46080 over 5184000. Applying the
uncensored first-hit weights gives the [work forecast](response.py)
$-1/30$. The alignment of this sign with the ordered writer is
supplied. Unknown mixtures of writing paths, extra circulating
edges or different prices need a fresh test.

## What the clock actually measures

At each carrier home start after receiving the probe, stop at
outgoing approval and count this carrier's own ready answers including
the departing one. Include the strict stop at 18 from the last
carrier's perspective. The 3–8 acknowledgement precedes this timing window.
The fresh partner stays in the upper doublet with fixed price $P$.
Conditional on any past, each carrier-ready question is accepted
independently by the partner with probability $q=e^{(\gamma-P)/16}$.
The carrier's own offered clock rate can vary. Repeated attempts
give another carrier tick almost surely. Therefore each interval
count is geometric with parameter $q$. The joint count distribution
is the product for the supplied list of partners.

Use $s=t=+1$ and these three routes.

* A travels 8–3–2–1–0–6–15–10–14–13–18.
* B travels 8–3–2–1–0–6–16–11–12–13–18.
* C travels 8–3–2–9–19–5–15–6–0–4–7–17–12–13–18.

| Path | Moves | Total half-unit bill | Signed work | Mean carrier ticks | 18's real-launch contrast |
|---|---:|---:|---:|---:|---:|
| A | 10 | 24 | 2 | 27.66825 | −.05145 |
| B | 10 | 24 | 2 | 27.66825 | −.13131 |
| C | 14 | 24 | 0 | 38.89245 | −.05117 |

A and B have identical joint distributions of carrier tick increments,
identical ordered prices and identical per-step bills. They even have
the same multiset of turns. Only the ordered port list differs among
the dynamical inputs to the calculation. The raw phase detector resolves
that difference. The exact time law for C follows from the longer
sequence of partner admissions. The experiment gives no independent
distance calibration. A and B have separate native checks and C is
a calculated prediction.

From the RER repository root run

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.settled.price
.venv/bin/python -B -m model.candidate_laws.duet.openwave.settled.rounded
~~~

## Can the phase change the next cancellation?

**2a · An observer can use the next offer, without reading a phase tag.**
For A and B stop guiding just after the ninth move, at home 13. Use
the real launch at 8. The carrier has price 26 in half units. The
vacancy at 18 still has 38. Sum the failed attempts and receiving
answers as before. Each path has the same ordered partner prices.
Consequently the numbers of carrier ready marks through each move
have the same joint law. Waits and the identities of previous contacts
can still differ.

Let Duet choose all subsequent offers. Count one if 13's first question
after arrival is also 18's first since opening and they cancel on it.
Count zero otherwise. Every trial counts. The chance the first question
touching either is the load comparison between them is
$(.65/30)/(5(.75/30)+4(.25/12))=13/125$. Both choices give the same
strict stop. No intervening question elsewhere can change the two
prices, hands, loads or their shared edge. The score equals this fraction
times the readiness of each. The first readiness at 18 is
$\exp((\gamma-19)/16)$ on both paths.

| Forecast | A | B |
|---|---:|---:|
| 13 ready at the first question | .488582453 | .488745044 |
| Cancellation given the requested offer | .175499355 | .175557758 |
| Free score over all releases | .018251933 | .018258007 |
| Free score with score coherences removed | .018206272 | .018206341 |

The [calculation](first.py) checks the carrier forecast against the
native comparison maps through arrival at 13. It repeats the prediction
with the off-diagonal entries between different work scores erased
after each turn. This changes both scores and cuts their difference
by a factor above 80. Erasing just the coherence between the triplet
and doublet gives the original scores, as [the coarse detector
argument](../BACKREACTION.md) requires. The [receipt](first.json)
records numerical predictions, with map agreement to $2\times10^{-12}$
on readiness. The difference of about six per million openings of this
selected panel would be difficult to resolve by direct counting.

All the change in this score comes from local admission. The observed
ordering of the ports can also be kept in a classical memory. This
comparison supplies neither a travel delay beyond admission nor a
measurement of propagation speed. The [four-offer control](BLIND.md)
isolates a turn in the triplet from a change in total bills or ticks
starting with the ordinary hand at every home.
