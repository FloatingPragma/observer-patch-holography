# How large a change of the shared record should the observers prepare?

**Use one fifth of the available change.** On the seven-owner aperture this maximizes the positive change of interior entropy. The frozen decoder misses fewer exterior reports throughout the positive sweep, even when the entropy change has turned negative. Comparing opposite preparations restores the direction of the small-signal reading with a calculable bias.

[Design](DESIGN.md) · [Readings and release hashes](readings.json) · [Replay](measure.py) · [Independent Shannon sums](test_response.py) · [Finite gravity hypotheses](../shared_source_closure/GRAVITY_CHAIN.md)

## What the observers compare

Inside 1597173365’s region, guards 1597173357 and 1597173370 pool their material histories and the initial electric reports. Exterior observer 1597173349 reads the contact charge before the two births. On separate copies the interior observers predict that charge from their histories and compare their answers with the exterior report. The order is the registered service order at the shared stations. The experiment uses no elapsed-time scale.

This is a reanalysis of 132 heralded openings on release `20261203-electric-seams-v1`. The replay verifies the two manifests, reconstructs the aperture on Level 202 cuts 3000 and 7904, and enumerates the commissioned preparations on each. The cuts share the construction. They supply a consistency check. Their agreement gives no independent sample count.

Start with equal opening weights. The [existing guard experiment](../shared_source_closure/guard_arms.py) marks four openings with sign +1, four with −1 and all others with zero. Use weight $(1+tσ)/132$ at each opening, $-1≤t≤1$. This is a controlled choice of frequencies. It preserves each owner's initial stock distribution and the joint electric and collar history distribution tested by the guard control. These equalities follow at every setting by linearity from the equal arm histograms, which the replay checks. The joined material readings can change. Equality of all ordinary stress readings has yet to be established.

## Exact finite comparison

Each row below groups histories by their ordinary count $d$ and change $v$ in units of one branch. Its probability per history is $(d+tv)/1056$. The first two columns come from comparing the interior reports alone. The last column counts how many distinct histories have the indicated pair.

| $d$ | $v$ | Histories |
| ---: | ---: | ---: |
| 1 | 0 | 208 |
| 2 | 0 | 384 |
| 1 | 1 | 32 |
| 1 | −1 | 16 |
| 2 | −1 | 16 |

An ordinary decoder tosses a fair coin on two completions and reads the unique charge otherwise. Its error is $25/66-t/132$. The first derivative of interior entropy at zero is $j=\ln(2)/66$ by [signed_recovery_source](../shared_source_closure/GravityChain.lean). For a finite preparation contrast, expanding the logarithm gives

$$
F(t)=S(P_t)-S(P_0)=tj-D(P_t\Vert P_0),\qquad
F'(t)=\frac1{66}\ln\frac{(1-t)(2-t)}{(1+t)^2}.
$$

Here $D$ is the sum of $P_t\ln(P_t/P_0)$ over the interior reports. The derivative follows by summing the last three rows. Its sign is the sign of $1-5t$ for $-1<t<1$. Thus the unique maximum occurs at $1/5$. The only other zero besides 0 lies strictly between $509/1280$ and $51/128$, or 0.39765625 and 0.3984375. For $t=a/b$ the script compares the integer products of $(bd)^{bd}$ and $(bd+av)^{bd+av}$ over histories, counting zero powers as one. Their log ratio divided by $1056b$ equals $F(t)$. This certifies the signs independently of decimal rounding.

| Setting | Frozen score change $tj$ in nats | Actual entropy change in nats |
| ---: | ---: | ---: |
| 1/5 | +0.00210045 | +0.00104881 |
| 1/4 | +0.00262556 | +0.00098287 |
| 1/2 | +0.00525112 | −0.00138977 |
| 1 | +0.01050223 | −0.02100446 |

Adding an independent fair bit doubles the histories and adds the same entropy to both preparations. Adding the actual exterior charge instead gives 1,056 equiprobable ordinary reports with 32 positive and 32 negative increments. Their finite entropy change is negative for either nonzero sign and their paired difference vanishes. The message the observer keeps matters.

For $0<t<1$ define $A(t)=(F(t)-F(-t))/2$. Then $A(0)=0$ and $A'(t)=\ln((4-t^2)/(1-t^2))/132$ is increasing. Integration gives

$$
 j < A(t)/t < \ln((4-t^2)/(1-t^2))/132 .
$$

Thus the symmetric comparison recovers the sign and bounds the residual bias. At $t=1/4$ the half difference is 0.00265587 nats. This comparison also rejects the exterior-charge control exactly.

## What this buys for OW-19 and OW-26

At $t=1/5$ the interior entropy change is 0.001048810137 nats. **If** this is the whole regional entropy change at matched ordinary contribution and proper volume, stationarity predicts a rim area change of $-0.001048810137/η$ in the ordinary area calibration. The combined error in entropy units must be strictly smaller than the signal to resolve its sign. At $t=1/2$ the same test predicts the opposite sign under those hypotheses. These are two distinct targets for an independently calibrated rim survey.

The first-variation identity by itself establishes no finite curvature response. Applying [matched_reader_difference](../shared_source_closure/GravityChain.lean) requires independently controlled entropy balance, ordinary stress, proper geometry and common coupling on this same region. The geometric implication is the one in the [Einstein derivation](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) and [finite stress proof](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean). The actual area comparison, physical selection of the preparation and the extension to a galactic source for motion and light are open. No grade changes.

Run from the repository root. The tests need only the committed receipt and the repository's Python dependencies. The replay needs the mounted archive described in [RUNS.md](../../../RUNS.md).

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.experiments.finite_source_response
python3 -B -m unittest "$p.test_response"
python3 -B -m "$p.measure"
~~~
