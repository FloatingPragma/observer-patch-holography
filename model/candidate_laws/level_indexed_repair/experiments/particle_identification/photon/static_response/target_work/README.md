# What does a second catcher do to the work the first one can collect?

When 33358336 launched one unit, catchers 32670721 and 33360896 saved **three grants and one grant respectively over eight launches**. Those numbers were predicted from measurements made with one catcher at a time. The same calculation predicted every component of **96 held panels** across all 15 pairs of catchers and one triple, each tested at all six sources. Adding the separate savings as if the catchers acted independently missed every panel. [Registered test](PLAN.md) · [Bilateral tickets and paid tasks](books.json.gz) · [Exact reader](read.py)

### 2a · What each receiver measured

Use the six-station ring of the [static response experiment](../README.md), with the exterior neighbour of 32670721 able to forward. The receivers to be tested start vacant; every other ring site holds one resident. Release one unmarked grant and let the ordinary repair clear. On a separate copy for each receiver, ask it to pay its ready door. On refusal, admit one grant there and try again. Its dark price is two grants. If it captured the release, it can pay for one grant. The difference is a job saving measured by the payer and its payee. A direct deposit at that receiver calibrates one unit of saving.

For the next shot the experiment restores resident counts and retains the doors left by the *science* payments. Each reported mean covers a full recurrence of those doors for one source and receiver configuration. There were 8,870 launches, plus dark trials and 180 matched-opening controls. All records reproduce on bounded Level 202 collars four and six. Every scientific contact is checked at both ends. These are exact means for specified cycles of preparations. The source choices and resets are supplied. No clock rate, distance or prior electric-field value enters the work measurement. [Acquisition](acquire.py)

| Launch | Receivers open together | Mean saved grants at those receivers |
| --- | --- | --- |
| 33358336 | 32670721, 33360896 | 3/8, 1/8 |
| 33360896 | 32670721 | 1/9 |
| 33360896 | 32670721, 33358336, 32676864 | 0, 1/7, 1/7 |

The last comparison is complete screening **of this capture**. A third receiving station saves nothing when the two stations between it and the source can intercept the release.

### Why the first six work surveys predict the rest

Let \(H_{ts}\) be catcher \(t\)'s mean saving for a launch at \(s\) when it alone is open inside the ring. It equals one at \(t\), zero at the exterior exits and the mean of its three neighbours at every other working site. To see the last statement, on a full recurrence a station pays each of its three doors equally often. Summing payments against any function with that averaging property cancels the contributions at every such station. The remaining balance equates admitted value to value at capture. A finite connected domain leading to absorbing exits has a unique such function, by the maximum principle. This reasoning concerns balanced tickets on cycles; a freely chosen door at each individual step is unnecessary.

Now open a set \(T\) of internal catchers. For each \(t\in T\), the preceding balance gives
\[
       H_{ts}=\sum_{u\in T} H_{tu}\,p_{us},
\]
where \(p_{us}\) is the mean work actually saved at \(u\) with all of \(T\) open. Each receiver saves at most one grant per shot. The measured systems have unique solutions. The reader solves them over the rationals using only the single-catcher prices, before comparing with the held panels.

**Recovering the original transfer response.** A separate calibration puts one grant at each catcher's exterior neighbour. Together with its two ring neighbours this gives all three incoming-source savings at \(t\). In the intact experiment let \(G_{ts}\) count mean payments *per door* at \(t\) from a launch at \(s\). Applying the same weighted balance on the intact ring leaves only the contribution at \(t\), so
\[
     G_{ts}=H_{ts}\Big/\Big(3-\sum_{v\sim t}H_{tv}\Big).
\]
This recovers all 36 earlier intact readings, including 23/51 at 33360896 for its own launch. The inferred matrix is reciprocal even though 13 of the 15 raw pairs of detector readings differ on exchanging source and catcher. Inverting it gives off-diagonal entries −1 for neighbouring ring sites and zero otherwise. Its row sums are ⅔ at 32670721 and one at each other site. Those numbers reproduce the independently observed loss at the partly returning exterior branch and the five ordinary exits. This reconstruction uses paid work, the surveyed three-door contacts and the same registered preparation cycle. [Independent intact measurements](../README.md#predicting-the-detector-change)

### Could an observer just count visits?

On 180 matched intact openings, replacing a passive observer with a vacant catcher preserved every science contact up to its first visit or the original exit. The mean passive first-visit fraction nevertheless differed from the active work saving in **all 30 off-diagonal source–receiver comparisons** when each apparatus retained its own doors between launches. For example, 32670721 saw at least one visit from 33360896 in 5/51 of the intact launches. It saved one grant in 1/9 of its own catcher launches. Stopping one flight changes which doors prepare the next.

This distinction survives separate fixed source and detector gains. In a reciprocal response the product of three directed readings around a triangle must equal the reverse product, since every local gain appears once on each side. The six single-catcher work surveys pass all twenty such comparisons. Passive first visits fail seventeen; the forward-to-reverse product ratio is 379/360 on the triangle through 32670721, 33358336 and 33360896. No positive gain per source and per receiver can restore reciprocity to those passive readings. This is a calibration control for OW-20, OW-23 and OW-29. Identifying electric work, measuring a physical radius or momentum scale, and recovering propagation at the observed speed remain open. [Six-station calculations](read.py)

Run `python3 -IBS read.py` for the independent checks or `python -IB acquire.py` with the simulator dependencies to reproduce the native measurements.

A continuously funded bank recovers the response and predicts the extra work on held collectors. Its two-source work contrast changes sign across a pump cycle. [Continuing experiment](continuing/README.md)

With equal total funding at different sources, one observer identifies which of five remote catchers changed. A third comparison exposes two changes invisible to the first two. [Balanced-source measurements and the range ambiguity](balanced_sources/README.md)

With two grants, an outer catcher can sometimes identify their common source. The incoming payment and the price of its next job test the prediction across every source pair. [Common-source detector](paired_releases/README.md)
