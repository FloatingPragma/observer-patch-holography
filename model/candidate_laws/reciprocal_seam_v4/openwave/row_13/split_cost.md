# What one end sign tells us about the price of a split report

**The entire set of split frequencies can be reproduced while the guide stays on its two low lines.** Two holders can distinguish this control from recording a real split. From the lowest launch their next exchange sign alone certifies an increase in conserved duration price above **.014 N or .004636 P** radians per four matched counts.

**2a Observer measurements (effective quantum fields).** This inference requires the calibrated guide and end reader. The way the intervening device works can be unknown. The price has no independent conversion to mechanical breakup work or rest energy.

[Derived record](split_cost.json) · [Replay](split_cost.py) · [Checks](test_split_cost.py) · [Original end readings](split_mark.md) · [Low-price calibration](rim_price.md#a-transfer-must-copy-the-entire-spacing)

## Keep the second reading independent

Use the [mobile N and P preparations](../row_14/mobile_charge.md) at any of the four offsets. The simulated trials use the Level 202 radius 7,904 path from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep nine exchanges, electric writes and waits, parked companion 1557806145, fixed exterior and parked faces. Assume both input and output remain in the same 12,600-dimensional colour-singlet inventory. Write Q for the span of the two lowest lines of the [conserved duration mean F](band_cost.md), transported to the chosen offset.

Ask the device whether any cut divides the nine occupied ranks into [two contiguous colour singlets](singlet_cuts.md). Keep both answers. Disconnect the device and resume the unaltered calendar. At the next visit C, immediately before their exchange, holders 1557806850 and 1557806862 read its odd sign including writes. Use the frequency r per original attempt, without conditioning on the device answer.

| End comparison at any offset | N | P |
|---|---:|---:|
| Any output supported in Q | < .099 | < .102 |
| Ideal split recording on any low input | > .200 | > .236 |
| Ideal split recording on line one | > .200 | > .270 |
| Weight necessarily outside Q from the second row | > .020 | > .032 |

For the last row let b bound the first row. The [two-outcome overlap inequality](low_return.md#motion-and-ordering-after-a-small-disturbance) gives outside weight at least (√(r(1−b))−√(b(1−r)))² when r>b. This applies to any output giving that rate, even entangled with an inaccessible receiver.

## A lower bound on price without opening the device

Pull the end projector E back through the free visits to the output of the device. Let C be its two-line block measured on undisturbed copies. The four probe probabilities a,b,x,y on lines one, two and the normalized sums with phases 1 and i give diagonal a,b and upper entry x−m+i(m−y), m=(a+b)/2. The marked trials give the second and third rows independently. We selected the witness below after inspecting these data.

| Guide | Second gap g | Remaining gap h | Shift β | Slope λ |
|---|---:|---:|---:|---:|
| N | .061 | .388 | .022 | .180 |
| P | .080 | .094 | .008 | .0468 |

The calibrated spectrum gives F−f₁ ≥ g P₂ + h(I−Q) for first price f₁ and second line projector P₂. Put B = βI + g P₂ + h(I−Q). To prove B ≥ λE it suffices to bound the largest eigenvalue of E B⁻¹ E by 1/λ, since E is a projector and the squared norm of E B⁻¹ᐟ² is the same in either product order. Put

    c = 1/(β+h),    D = diag(1/β−c, 1/(β+g)−c).

On the range of E the inverse compression is cI plus a positive operator whose nonzero eigenvalues are those of √D C √D. Indeed B⁻¹−cI is D on Q and zero elsewhere. The [integer and rational checks](split_cost.py) verify

    C ≤ (1/λ−c) D⁻¹.

Thus **mean F ≥ f₁ + λr − β** on the whole calibrated inventory. Starting at f₁ gives the stated increase. If the incoming mean exceeds f₁ by at most Δ, the guaranteed gain drops to λr − β − Δ. The end sign alone cannot bound Δ. It persists on later undisturbed copies. The sign measurement can itself disturb the guide, so this prices the output before that measurement. If the combined receiver and guide conserve the sum of their prices, the receiver must supply the increase. The inference about the guide needs no such assumption. It does not certify that an unknown device actually made a split.

## A control with the same first record

Calibrate the compressed split effect S on Q from the four [split probabilities](singlet_cuts.json) alone at each offset. Let its eigenvalues be l and l+d, and prepare a separate identical guide in the upper eigenvector v on N or the lower eigenvector v on P. Randomly choose one of three operations.

* With probability 2d measure the [whole-guide exchange sign](low_return.md) with the reference. Report yes for even on N or odd on P.
* With probability l−d on N or l on P, report yes without acting.
* Otherwise report no without acting.

All weights are nonnegative here. For overlap w with v the sign frequencies are (1±w)/2. The yes probability is therefore l+dw on N or l+d−dw on P, exactly the split reading for **every** low input under exact calibration. Removing the reference coherence loses the phase contrast. This is a supplied collective apparatus and does not reproduce a projective split on the full inventory.

The exchange comparison commutes with the sum of the two guide prices. Ignoring its answer averages the two guide marginals on that branch. Overall the first guide retains weight 1−d of its original preparation and gets weight d of the reference. It stays in Q, so the first row of the end comparison applies. From line one its increase is d |⟨2|v⟩|² (f₂−f₁), below .00010 on N and .00025 on P for the control built from the rounded table. The unused reference is a supplied resource. No cost of preparing it is included.

## Accuracy and replay

Use .00002 per end probability including preparation and transport errors. The operator error is at most .00008 by row sums. The tests include that allowance on the two-line blocks and .0004 per low price with the [complementary sector bounds](slot_floor.md#checking-the-extra-lines). The control matches the rounded split effect, within the earlier .00002 operator budget of the calibrated effect before further implementation errors. Divide receipt numbers except hashes and flags by 10⁹. Each control row gives sign-test probability, unconditional idle yes probability and transferred fraction of the low spacing. The local sign and its calibration are independent of that construction. These are derived bounds on simulated frequencies, with no claim of laboratory precision.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.split_cost"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_split_cost" "$p.test_split_mark" "$p.test_rim_price"
~~~
