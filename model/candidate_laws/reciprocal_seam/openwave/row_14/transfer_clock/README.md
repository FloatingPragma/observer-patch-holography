# A clock on both sides of the same nine

**The outside probe changes what the clock reads, and the size of the change follows the measured charge profile.** Move the probe along the same eight links on both [camera layouts](../camera_release/README.md). On I the positive minus neutral transition falls by **1/6** of a field work unit. On II it stays fixed. Even with a separate gap for each layout, any account adding a common price for each probe location must miss at least one reading by **1/24**.

The experiment compares doing the same transfer just before or just after one free field update. A separate clock measures the work of moving a negative charge along an initially clear track. Relative to the eight-link track the neutral preparation has a positive excess on both layouts. With the nearer track the sign reverses. The comparisons resolve a response of the prepared group to its companion. **An independent rest ordering is still open.**

[Design](DESIGN.md) · [Contacts and clock](gate.py) · [Transfer](read.py) · [Records](clock.json) · [Tests](test_clock.py) · [Scalar implications](Clock.lean)

## Who compares what

Use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [enrolments](../../row_13/contrast_floor/camera/README.md) and two overlapping layouts refer to the same archived encounters. The new preparations and clock readings are predictions for commissioned copies. Each participating observer counts one continuing record. Equal counts are aligned under [c2–c6](../../../SPEC.md#declared-construction). No translation, absolute time origin or physical length calibration is assumed.

The nine are fixed before their charges are opened. Their unique central owner 1553016904 measures positive charge at contact distances zero and one and negative charge at two and three on the neutral preparation N. P carries +e. On the [same preparation](../camera_release/record.json) the resolved exchange score exceeds seven on both branches after one free field comparison. The original herald costs 1/3456 per selected probe class given the prepared inputs. Keep every admitted word. Use separate copies for the exchange test, shell readings and timing test.

Choose the original outside owner 1553016911, opposite owner 1553065137 or near owner 1553016898. For the two new choices move the neutral upper label from the original probe to the chosen vacancy by a transposition before the test. On all 81 N charge assignments every intermediate stock returns and the total displacement vanishes on every link. The parked interval between field steps permits ordered exchanges. The new probes and all unused exterior vacancies are supplied. Their presence changes no enrolled face.

## Transfer the entire preparation

N has one weak label in each triple and one outside. The outside label and one exceptional triple read upper. The other two read lower. Exchange the probe with the first of the latter two in A, B, C order. Exchange the exceptional weak label with the remaining lower one. Each endpoint transposition on the tree uses the path in order and then all except its last edge in reverse. Every intermediate label returns. The resulting P has the weak labels complemented in place, the exceptional triple unchanged, and all six colours at their original owners.

The weak slots and exceptional triple are identical before and after the transfer. A supplied coherent controller can use these quantities to select its two paths and erase the selection using the output. The booking sequence takes 2 to 20 full exchanges without an intervening field step. The [camera source](../camera_release/measure.py) gives the same relative amplitudes (−1,2,−1) for each probe choice and collar. The regional permutations depend only on weak slots and colours. The code checks all 3,888 supported words per collar and probe location, including the signs of the 48 colour terms. On the tree there is a unique electric displacement with these final divergences and zero field outside. Thus an immediate transfer gives the P opening up to a common phase within the collar. The probe relocation and the same tree argument also give P directly at the new exit. The nine-site comparison paths and charge differences within a given sector are unchanged. The one-record exchange bounds apply there too.

On matched copies run the transfer before the free interval on one arm and after it on the other. In the intervening interval the early arm has P and the late arm N. At the end both arms give the same material word. The detector compares their phases without keeping a record of which arm moved first. The two angles are read separately for each final word. The final words have weights (1,4,1)/162 per weak placement with colours summed. No identification of two distinct colour alternatives is needed.

## How the clock reads a sign

Let T translate the electric reading by d on the selected word, with the [native signed swap](../../../electric.py). Write U = U_B U_E for the field update in the [declared electric convention](../../../SPEC.md#declared-construction). Its electric phase on a reading x is −‖x‖²/108 in radians. The subsequent magnetic factor commutes with the electric translation. The early and late vectors are UTψ and TUψ. With balanced arms the two pointer probabilities at either angle are the squared norms of (early ± z late)/2 for z equal to 1 or i. The first plus-minus difference plus i times the second therefore gives the expectation of

    U† T† U T = exp[−i (2 x·d + ‖d‖²)/108].

This uses the full seam-local electric factor including the longitudinal phase and no extra unknown matter clock. The electric expectation in the displaced ground reference has a positive Gaussian attenuation. Its angle is exactly

    θ = −(2 E·d + ‖d‖²)/108,        E = mean opening electric reading.

The phase is measured from the pointer. E enters the prediction. At the balanced opening the magnetic displacement is zero. The [independent work comparison](../cut_work/README.md) gives ΔW = −6θ. Average **after** reading each angle. A phase of the unresolved sum would give a different statistic.

In a moving mode of eigenvalue λ the [ground variance](../../row_13/persistent_comparison/README.md#why-the-bounds-hold-for-every-recorded-wait) of the electric coordinate is κλ/(2ω) with κ = 18 and ω² = λ(1−λ/36). Hence the negative logarithm of the visibility is at most ‖d‖² times the maximum of λ/(648ω). The [universal area bound](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) gives λ ≤ 9, so this coefficient is below 0.005346. The rational lower estimate (1−loss/64)⁶⁴ gives visibility at least **0.398217** on every resolved word, including the longest displacement with ‖d‖² = 171. All target angles have magnitude at most 31/36 radians. The probabilities are exact comparisons with bounded contrast, without a finite count claim. Copying the timing choice makes the two arms orthogonal and removes the signal.

**Calibration.** For each used edge prepare an upper receiver, an electric displacement of zero there and a donor on the other side. Balance the donor with three stocks off the edge. Send first a lower, then on fresh copies a colour. The respective changes oriented from the donor are +3 and −1 thirds. For an electric factor with quadratic coefficient g and a repeatable extra linear phase −a x the two angles are

    b = −9g − 3a,       s = −g + a.

This fixes g = −(b+3s)/12 and a = s+g on the calibrated principal branch. The declared readings yield 1/108 and zero. A test adds the gradient of a potential at the probe, shifting every target angle by 1/20. The contact calibrations recover and remove it. Arbitrary sector phases, phase wrapping and an uncalibrated matter contribution are outside this inference.

## A prediction from the cuts alone

| Layout | P minus N at original | At opposite | At near | Opposite minus original |
| --- | ---: | ---: | ---: | ---: |
| I | 19/18 | 8/9 | 19/18 | −1/6 |
| II | 53/54 | 53/54 | 53/54 | 0 |

Here is a second calculation using just the nine signed charge means and contact distances. In units of e let mᵢ be the measured P mean at site i. They sum to one. Along the path from probe p to q, an edge initially has mean outward field 3(M−1) in thirds, where M sums the mᵢ on the p side. Moving the outside negative unit to q adds +3. The mean square difference divided by 18 is M−1/2, since the shift is fixed even when individual readings fluctuate. N's upper moves at zero charge. Summing over the path gives

    Δ(q) − Δ(p) = Σᵢ mᵢ [dist(i,q) − dist(i,p)]/2.

Each outer triple contributes three sites of weight 1/6. The three middle sites have zero mean. Layout II moves a weight of 1/6 from a site at distances (3,5) to one at (3,7), in original and opposite order. This predicts the entire 1/6 change. The nearby exit has the original distances to all nine. It gives zero shift on both layouts. The circuit checks the same result through the pointer for each word independently.

For any model Δ(layout, exit) = gap(layout) + cost(exit), the two opposite-minus-original shifts must agree. If every fitted reading has error at most ε, their difference is bounded by 4ε. The best possible maximum error is **1/24**. The [receipt](clock.json) supplies an attaining fit including the nearby check. A simultaneous error strictly below 1/144 radian on each calibrated mean angle would resolve this failure. A layout-dependent interaction remains possible and is measured here.

## What a separate negative-carrier standard can establish

On fresh copies use the same path between the two outside owners. Place one lower at the second exit, balance it with three nearby colour singles off the path and leave the track clear, with an upper at the original end. Compare sending the lower early and late. Its measured angle is −2/3 on eight links and −1/6 on two. Each clear link costs 1/2. Call the whole standard reading R. Compare it with the two whole target transitions, using the same time and work unit. No share of a link has been assigned to either end.

| Standard | R | [R − Δ(original) − Δ(second)]/2 on I | On II |
| --- | ---: | ---: | ---: |
| Opposite, eight links | 4 | +37/36 | +55/54 |
| Near, two links | 1 | −5/9 | −13/27 |

The opposite-route signs even survive replacing R by the sum of clear-link calibrations from any one fixed interior site to the two probes, or by any mixture with the same site law at both ends. The distances sum to at least eight. The [scalar checks](Clock.lean) cover this triangle inequality implication, the clock calibration and the four-reading error bound.

The excess compares a real transfer cost in the model with a different measured transfer. The nearby control shows why assigning that excess to the nine as their rest difference would require an independent identification of the standard. The clock measures the full electromagnetic transition in its declared phase convention. It cannot establish that the free composite carries the standard's contribution, or exclude a further rest or support response. A recoil or release test has to identify the same group and its companion on a common independent reference. Physical proton and neutron identification and a physical range calibration also remain open.

## Replay

From the RER root with Python, NetworkX, NumPy and SciPy, using the deposited camera and manifest. The first command checks the source receipt. The next replays the new clock and compares the complete output. Each bank's `words` array lists angle, squared displacement and booking count in lexicographic order of the three weak slots and exceptional triple, each starting at zero. Calibration rows give donor, receiver, balancing addresses and both angles. The tests independently reconstruct each angle by pair distances, integrate both arms against a Gaussian on a limiting mode and check the extra linear phase.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14
python3 -B -m "$m.camera_release.measure"
python3 -B -m "$m.transfer_clock.read"
python3 -B -m unittest "$m.transfer_clock.test_clock"
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_14/transfer_clock/Clock.lean
~~~
