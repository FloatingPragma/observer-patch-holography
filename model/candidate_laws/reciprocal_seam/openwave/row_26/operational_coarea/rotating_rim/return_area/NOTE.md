# Two local work readings predict a change in light across the sphere

Observer 59 and neighbour 58 compare their first material exchange. What can they tell a receiver far away? On prepared copies they can predict how much of the sphere's light response the receiver group will lose on average. The same test works at 22 and 28. **One of the work readings alone gives an incorrect prediction even with perfect precision.** The second tells the observers how often the participating contact is the last link left. A loop of light cannot circulate through that link.

**Compare the same two flashes.** [Two material hands](hands/NOTE.md) give the same interval after electrical calibration. A [two-boundary test](lapse/NOTE.md) predicts a static clock ratio from proper and optical areas on those boundaries. The existing measurements give the wrong sign for one far-reference identification. A [rotation test](rays/NOTE.md) also reverses the relative delay and turn in a periodic continuation.

The result is a relation between observer records selected by the first successful repair. A change of the prepared stocks changes which trials pass the trigger. No stock changes an already sealed offer. There is no inference here that loading a body makes it pull on another body.

[Design and sequence of tests](DESIGN.md) · [All offers](all.json) · [Replay](all_offers.py) · [Proof of the two-reading implication](Marked.lean) · [Independent tests](test_returns.py)

**When X and Y must both detect the same external flash, one work reading suffices.** On both spheres the signal requirement removes exactly the one-contact cases. [Common flash, finite proof and controls](LISTEN.md)

## What the observers do

Use the Level 1 and Level 2 journals of release 20261203-electric-seams-v1, seed 2026120113. The [signed returns](pulses.json) identify the manifests, journal hashes and Collider sources. Use both the registered surrounding enrollment and a fully enrolled control. These are simulated follow-ups. Only the wiring and priority come from the journals.

* Call the centre X and its three addresses Y, B, C in priority order. The full test uses 59 with 58, 56, 57 and 22 with 28, 23, 9. Prepare X double, Y vacant and the two spares with a joint stock distribution independent of the offers. The spares may be correlated. Only the first live spare can trigger when Y is absent. The six outside witnesses carry neutral upper singles. Provision the outgoing electric comparisons as below. Retain a trial if the **first enrolled service at X** gives a strict birth. Keep all four coherent exits for work measurements, using diagnostic copies for stock comparisons. No selection on the exit is allowed.
* Enumerate all eight choices of the central offers. Use independent refusal probability $q=31/256$ from the two endpoint votes. This is an ideal ensemble of resealed trials. Complete isolation has probability $q^3$, is counted as a failure and cannot carry an isolated uncompensated double. No charged isolated chart is prepared. The seven active possibilities have 49 candidate stock pairs each. Every pair with Y enrolled succeeds. With Y absent only the seven pairs with the first live spare vacant succeed at uniform stocks. [Stock decoder and first-service rule](../../consensus_code/README.md)
* On separate copies sum the material and electric readings on all contacts touching Y. Call the conditional mean $W$. Also read the first serviced contact alone, giving mean $U$. The two overlap. Never add them to estimate the conserved energy of a body. The local cost is eight times squared load contrast, plus the odd exchange probability, plus mean squared electric flux in thirds divided by 18. The [electric gain](../../../../row_27/tagged_clock_survey/rate_identification/README.md) is commissioned.
* On the fully open central comparison, launch signed electric loops, then record their returns at X. Use those local histories as optical pilots. With the material parked, all the faces on each resealed chart repeat their own loop launches and pool the magnetic returns at their launch sites. Subtract a blank on the same preparation. All four exits satisfy electric balance with the specified exterior return tree. Each active mask also has a four-advance blank check on every accepted exit. Linear propagation makes the subtracted returns independent of additive background fields.

## Derive the two numbers before predicting the light

With two or three live contacts the first pointer is $-3/2$. Split the remaining outward flux equally among the other live contacts. With only one contact it carries $-3$ by Gauss balance. Split each leaf's remaining divergence equally across its two external witnesses. With a centred pointer the strict pair has odd probability one and mean squared flux $9/4$. With one surviving link the exit fluxes are $-3,-3,0,0$ with equal weights and unchanged parity. When Y serves, each external pair at Y has odd probability $1/4$. If Y is cut off, its two external pairs each cost $8+1/2$.

| Event | Work touching Y | First-contact work | Missing contacts |
|---|---:|---:|---:|
| Y serves, both spares live | 27/16 | 9/8 | 0 |
| Y serves, one spare live | 27/16 | 9/8 | 1 |
| Only Y serves | 2 | 5/4 | 2 |
| Y absent, both spares live | 17 | 9/8 | 1 |
| Y absent, one spare live | 17 | 5/4 | 2 |

Why choose Y? Replace a neutral upper spare by a vacancy with the same charge and the same fields on an open trial. The changes in the four incident work readings in X,Y,B,C order are $(33,0,101,0)/4$ or $(33,0,0,101)/4$. Among nonnegative sums with constant weights, only a multiple of Y's reading is insensitive to both changes. Its constancy within the first two rows holds for every stock pair. The last-link distinction remains. [Eight work panels](marked.json) · [Work calculation](marked.py) · [Lean uniqueness proof](Marked.lean)

Write $p$ for the fraction of retained trials with Y absent, $z$ for the fraction with just one surviving contact and $K$ for the number missing. At spare vacancy rates $r,t$ the acceptance probability is $(1-q)(1+qr+q^2t)$. Whenever Y is live, acceptance is certain, so the spares then have their original independent offer probabilities. Therefore

$$
 W_0=27/16+5q^2/16,\qquad p=\frac{W-W_0}{17-W_0},\qquad z=8U-9.
$$

A nonzero count costs one unit and a double closure one more. The probability of no closures is $(1-p)(1-q)^2$. Thus for any two such preparations

$$
 \boxed{\Delta\langle K\rangle=(1-q)^2\frac{\Delta W}{17-W_0}+8\Delta U.}
$$

[Theorem two_readings](Marked.lean) proves the cleared identity for both spare rates varying independently. When the spare vacancy rates agree, $307118987\Delta\langle K\rangle=19537920\Delta W$. This latter shortcut fails with unequal rates.

## Test the area with light

The [local trace identity](LIMIT.md) and [finite matrix proof](Trace.lean) let X predict the loss of the whole optical trace for a single missing contact from that contact's open return. Use the same 448 advances and all three generating-series arguments 0.7, 0.8 and 0.9. The 36 one-closure predictions agree with the independent trace calculation within $2.0\times10^{-8}$ regular units.

For a pair of missing contacts the three outward differences sum to zero. Let $g_i$ be the calibrated diagonal resolvent return from each. Two independent differences give a Gram determinant $g_1g_2-(g_3-g_1-g_2)^2/4$. Apply the same second logarithmic derivative to this determinant. In the magnetic trace formula the dimension loss is now **two**. All three choices of the surviving bridge return identical magnetic traces on a given surrounding chart. This forecast works on the irregular spheres too.

Write $L_Y,L_B,L_C,L_T$ for those locally predicted losses, with T the triple face. Conditional on Y present the lone spare losses have probabilities $q(1-q)$ each and the triple face has probability $q^2$. The residual mass $z-(1-p)q^2$ of triple faces has Y absent. The finite optical prediction follows directly,

$$
 L=(1-p)\big[q(1-q)(L_B+L_C)+q^2 L_Y\big]+p L_Y+z(L_T-L_Y).
$$

| Spare preparation | Mean work at Y | First work | Predicted regular loss | Measured loss at 59, registered surroundings, argument 0.7 |
|---|---:|---:|---:|---:|
| Uniform | 1.983315 | 1.127312 | 0.260715 | 0.214744 |
| Same Y work | 1.983315 | 1.127255 | 0.260263 | 0.214347 |
| Same bridge frequency, lower Y work | 1.926049 | 1.127312 | 0.257825 | 0.212806 |
| Same bridge frequency, higher Y work | 2.040148 | 1.127312 | 0.263583 | 0.216668 |

The equal-work control sets $(r,t)=(1/7+q/28,1/7-1/28)$. For the fixed-bridge pair set $r=1/7+h$ and $t=1/7-h(1-z_0/q)/(1-z_0)$ with $h=\pm1/28$ and $z_0=961/51961$. All are realizable by interchanging probability between the two neutral labels. The other two panels interchange the [charge-preserving spare preparations](births.json) with equal probability before service. The 72 comparisons (six distributions, two centres, two surroundings, three widths) agree within $3\times10^{-9}$ in the stored means. These are recombinations of the same conditional response records, not 72 independent draws. No gravitational parameter enters.

In a growing regular patch the losses become 1, 1, 1 and 2. Two independent calibrations establish this for the angular chart. The [timed returns](LIMIT.md) measure the density of long waves. The [speed test](SPEED.md) uses their propagation in four directions on a periodic array. The [adjacent double closure](DOUBLE.md) has a separate calculation. Holding a small sphere fixed and narrowing the filter to zero gives zero loss. This limit cannot be interchanged with growing the patch.

## What is stationary?

Let $Q$ be the original mask distribution conditional on at least one contact, $P$ the distribution after the trigger and $P_0$ its uniform-stock reference. Put $I=-D(P\Vert Q)$ with natural logarithms. The uniform acceptance weights are $7^{-j}$ for $j$ the indicator that Y is absent. The [finite identity and remainder bound](Relative.lean) give

$$
 I-I_0=\log(7)(p-p_0)-D(P\Vert P_0).
$$

Thus on any smooth change through the reference, $dI=\log(7)\,dW/(17-W_0)$. The conditional entropy of the exterior stock pair has the opposite slope because the uniform conditional alphabets have 49 or 7 words. At fixed $U$ the **regular** optical area response $dA_{\rm opt}=-a\,d\langle K\rangle$ obeys

$$
 dI+\frac{\log 7}{a(1-q)^2}\,dA_{\rm opt}=0.
$$

Here $a$ is one ordinary angular area unit. With variable $U$ the additional term in the area loss is $8a\,dU$. The work and acceptance relation is exact at finite changes. The entropy balance is a first variation. Minus relative entropy uses the original offer frequencies as reference. On a binary equal-offer test it differs from Shannon entropy by a constant. On the native binary odds the Shannon slope is $\log(7\cdot225/31)$, so silently replacing one with the other would change the prediction.

The [earlier binary test](birth.py) used the commissioned orders 57,58,56 at 59 and 9,23,28 at 22. Summing each incident contact once gives $12277/672$ open, $4559/168$ with Y missing and $2629/168$ with C missing. The two cuts move that energy in **opposite** directions even though each loses an optical unit in the regular limit. Including the chosen exterior field and compensators in [the full ledger](births.json) preserves the sign contrast. This is why the observer, preparation and trigger matter.

## Does this finish the Einstein premise?

The work forecasts the optical loss in the retained ensemble. Without the trigger the sealed offer probabilities are unchanged under every stock tilt and the mean free optical response stays fixed. A detector counting the total assigned corner weight always sees the same amount. Equal bridge frequency constrains a local circulation test. It has no established conversion to equal proper three-volume. The independent [five-owner clock and stress comparison](../../../vacuum_release/resonant/modular/calibration/NOTE.md) uses another source.

To use the [static exterior implication](../../../../experiments/static_exterior/README.md), identify the physical modular variation and proper boundary of **one** family of regions from its clocks and ranges. For this proposed reader the key test is whether the extra $8a\,dU$ is exactly the correction for holding the proper volume fixed, and whether its work has the proper stress weight. Neither follows from the optical identities. The same chain must give an independent mass scale and the exterior clock rate, for example from the second, radially moving comparison in the static proof. Even with a spatial area profile, a constant lapse could give zero acceleration. With those premises proved, the theorem supplies the tiny acceleration without requiring direct detection.

## Replay

With the sibling Collider checkout and Node available, run from the research repository root.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area
for test in pulse birth marked all_offers angular double
do
  python -B -m "$pkg.$test" --verify
done
dir=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/return_area
python -B -m pytest -p no:cacheprovider -W error -q "$dir"
for proof in Trace Angular Relative Marked
do
  (cd Lean && lake env lean -j2 -DwarningAsError=true "../$dir/$proof.lean")
done
~~~
