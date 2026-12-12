# What does a return rate of five eighths tell the observers?

**Without choosing a neutral product, a station measures the same return probability on all twelve ports. The electric comparison gives the same answer, 5/8.** If the two products carry definite real shares of a common parent, every split that gives that answer is integral. The comparison leaves a whole-number ambiguity. It also leaves a question about the law. Why should the electric link give the material answer?

[Design and choices](DESIGN.md) · [Calculation](measure.py) · [Parent exchange](parent.mjs) · [Returns](returns.json) · [Exact real-number theorem](Whole.lean) · [Tests](test_measure.py)

## The two readings

A and B are Level 202 observers 1569405423 and 1569405422. C is A's vacant neighbour 1569405421. The [catalogue match](../order_stabilizer/catalogue/README.md) identifies the conversion. It has no booked delivery. The [instrument](../order_stabilizer/README.md) uses fresh copies, with each of the four strict terms at weight ¼. B keeps its product. A and C split a full exchange coherently and undo the split after the exposure. Both report which end is occupied. The exchange transports the electric record in each path. An exchange followed by its inverse restores that record. Copying the path before recombination reduces every return probability to ½.

Use one of two exposures, holding free propagation fixed. The exposure count orders operations on each copy. It gives no elapsed time.

* For the material reading, A applies the same signed π/6 turn four times. A vacancy is unaffected. A separately prepared double follows the determinant of the weak turn. No electric weight or stock identified as neutral enters this operation.
* For the electric reading, leave the stock alone. Calibrate a phase of 2π/3 on a separate double's exchange with C, using the outward change relative to the opening. A measures +3 raw units and then −3 on reversing the exchange. Use the same gain on every product. The phase on the link, the splitters and the final joint comparison are supplied apparatus. The archived programme takes no such measurements.

For a weak matrix $U$ the occupied arm of the return has amplitude $(I+U)x/2$ for input $x$. Pooling B's two equiprobable reports measures
$P=1/2+\operatorname{Re}\operatorname{tr}(U)/4$.
An individual result need not equal this average. With $T=2\pi/3$, a fixed port has eigenvalues $1,e^{-iT}$ by the [material rule](../../../SPEC.md#material-repair-and-booked-measurements). The double's return is $(1+\cos T)/2=1/4$. The two products average to $(1+1/4)/2=5/8$.

| Setting | Return at A | Double |
|---|---:|---:|
| Same port four times, either sign | 0.625 | 0.25 |
| Three exposures and one at the opposite port | 0.71650635 | 0.25 |
| Two at each opposite port | 0.750 | 0.25 |
| Deployed link, calibrated by the parent | 0.625 | 0.25 |
| Link carrying ¼ and ¾ | 0.71650635 | 0.25 |
| Link carrying two halves | 0.750 | 0.25 |

The same material controls can give the last two rates without changing the electric rule. Conversely, changing just the electric rule preserves every material rate. A universal minimum principle for the electric response does not follow from this detector.

## The sharp implication

If $x$ and $1-x$ are the two sharp transfers normalized by the parent, the link gives

$$P(x)=\tfrac12+\tfrac14[\cos(Tx)+\cos(T(1-x))]
=\tfrac12+\tfrac14\cos(T(x-1/2)).$$

By [third_turn_iff](Whole.lean), $P(x)=5/8$ exactly when $x=3n$ or $x=1+3n$ for integer $n$. Both shares are integers. No sign bound or unwrap convention enters. The theorem also gives the analogous classes at $2\pi/k$ for any real $k>2$ and proves integrality when $k$ is an integer. The pair $(−3,4)$ passes. The [separate routed comparison](../port_reference/routing/README.md) rejects that pair, and the [order measurement](../../experiments/return_balance/README.md) tests the full gap. Sharp regional statements also require the same source and the [closed-cut implication](../ChargeSector.lean).

The proof uses one fixed pair of shares across the preparations. A mixture of $(2,−1)$ with weight ¼ and two halves with weight ¾ also gives 5/8. It fails that premise. The rates here are exact probabilities on the finite construction. Errors smaller than 1/16 per alternative separate the predicted whole and half intervals. A finite error on a rate cannot certify exact integrality.

## Why a changing port cannot hide at the minimum

Remove the common phase $e^{-i\pi/12}$ from each positive pulse. The remaining unit quaternion lies at angular distance $t=\pi/12$ from identity on the unit three-sphere. A product of four lies at distance $a\le4t$ by the triangle inequality. Equality needs all four arcs on the same shortest great-circle arc, hence four equal axes. The return is $1/2+\cos(a)/4$. Only the twelve repeated words minimize it among all 20,736 ordered words. A classical mixture attaining the minimum is supported entirely there. With six positive turns the common phase is $-i$ and the unit-quaternion trace is real. Every word then gives ½. [All 12⁶ checks](test_measure.py)

For distinct axes the maximum dot product is $r=1/\sqrt5$ from the icosahedral frame. Three identical turns and one neighbour attain scalar
$\cos(3t)\cos t-r\sin(3t)\sin t$.
All other mixed words can be cyclically rotated into two pairs with different axes within each pair. Each pair has scalar at least $b=\cos^2t-r\sin^2t$, so their product has scalar at least $2b^2-1$, strictly larger than the three-and-one minimum. The 240 nearest alternatives therefore give 0.65029173336, a gap of 0.02529173336.

B can also report its label to A. The deployed link then gives returns ¼ and 1. None of the four-positive-turn words gives both. Even at the minimum the positive port axes miss the two product directions. In contrast 276 words match the two separate half-charge returns. [Routing the two products differently](../port_reference/routing/README.md) removes the first discrepancy with a longer material programme. This distinction prevents interpreting a trace match alone as equality of the two experiments.

The comparison is conditional evidence for [OW-01](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690). The signed ports and the sharp electric response are specified separately. The theorem discharges the inverse problem given the electric return. It gives no independent reason for the electric rule to select that rate.

## Replay

From the RER root with the Collider beside it, run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/primitive_character
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.primitive_character.measure
.venv/bin/python -B -m pytest -q "$p"
(cd Lean && lake env lean -DwarningAsError=true "../$p/Whole.lean")
~~~

Release `20261203-electric-seams-v1`. The [receipt](returns.json) includes the run register SHA-256. The programme checks the camera, engine and contact hashes and recomputes the parent reference and source terms.
