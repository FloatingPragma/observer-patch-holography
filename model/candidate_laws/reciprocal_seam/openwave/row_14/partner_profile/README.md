# What determines the sign of the inner charge?

On a complete 80-observer sphere, observers 0 and 4 compared the charge around their two groups. When the outside probe at 37 identified a neutral target, the two groups together always held **+e/3**. The third group around 9 held **−e/3**. The same signs follow from the fluctuations of the electric readings before anyone sorts the copies by the probe. Resolving the individual sites changes the inferred distribution. The electric work difference between the two targets lies entirely on the link to the probe. [Readings](readings.json) · [Design and controls](DESIGN.md) · [Finite proof](Profile.lean)

## Where the charges come from

Three groups each have two coloured tips with one common neighbour. Call the three neighbours A, B and C. Records of colour exchange identify the tip pairs on the [prepared singlet](../../row_13/recovered_constituents/README.md). The closest two neighbours A and B share a link. C shares a link with an outside probe P. It takes at least three enrolled links to reach C or P from either A or B. This fixes the two inner groups without consulting their charge readings.

For example the three pairs at 0, 4 and 9 are (3,16), (7,8) and (6,11). At Level 202 the first A, B, C and P are 1557806850, 1557806862, 1557806144 and 1557804672. The experiment uses the actual enrolments from release `20261203-electric-seams-v1`. The prepared colours, the two double-vacancy encounters AB and CP, the initial electric reference and the isolated comparison are supplied. [Run identities and native gateway survey](readings.json) · [Collider columns](../../../particles/standard_model/quark_flavour/columns.mjs)

Each encounter puts a neutral upper stock at one end and a negative lower at the other. Each coloured tip contributes one third in the calibrated charge table. The holders compare opposite readings at every facing link and sum the outward readings around each group. Each outcome below has probability ¼, summing over both outcomes of each collar coin. These are computed probabilities. The controls keep all four alternatives.

| Reading at P | Charge at A, B and C, in thirds | Charge of the nine sites |
|---|---|---|
| Upper | +2, −1, −1 | 0 |
| Upper | −1, +2, −1 | 0 |
| Lower | +2, −1, +2 | +e |
| Lower | −1, +2, +2 | +e |

The 48 colour words have identical charge and are restored on the returned exchanges. The replay checks their charges and uses one representative. The [collective weak comparison](../../../particles/standard_model/quark_flavour/README.md) coherently combines the three possible exchanges with P on a separate copy. Its common output has probability zero, rising to 4/9 after changing one repair sign and 1/3 if the route is copied. The sign change leaves the charge probabilities fixed. This distinguishes the phase test from the charge measurement.

## Predicting the signs without choosing a charge outcome

Let V be the sum of the variances of the signed link readings in thirds, counted once per link, divided by 18. Include **both** probe outcomes. Suppose each assignment and its opposite have equal weight. On each pair, the link differences divided by three must be integers. The calculation checks these premises directly, including the alternative rule below. Let f be the fraction of neutral targets whose sole upper is at C. The inner charge in units of e has mean 1/3 − f.

Each pair of opposite assignments contributes at least the sum of squared whole differences divided by eight to V, weighted by the pair probability. This follows by expanding around the pair mean. For an integer z, z² ≥ z. At isolated cuts around A and C the whole differences each sum to one after orientation. Their boundaries share no link, so the sum of squares is at least two. If C and P are both upper on the neutral assignment, A and B together differ by two whole units from the opposite assignment. Expanding the AB cut by zero, one and two steps gives three disjoint boundaries, each with difference two. The sum of squares is at least six.

Thus V ≥ (2 + 4f)/8 and the inner mean is at least **1/3 − 2(V − 1/4)**. An upper error bound below 5/12 on V certifies both signs. The [Lean proof](Profile.lean) checks the integer cut inequalities, the variance decomposition inequality and the implication after clearing denominators. The [replay](measure.py) checks the physical inputs on each layout. The proof permits any additional variance between the pair means.

On all 537 connected layouts in this class on Level 1 and 14 surveyed layouts at the two Level 202 centres, all four orientations gave V = 1/4. Only the two repair links fluctuate. The bound forces f = 0 and the direct neutral cuts confirm it. A sharp control sends contacts down the occupied B–C path and back, omitting the last contact on return. Under the quiet rule all singles stay where they are. A changed rule exchanges two singles on each such contact. The intermediate holders recover their original stocks while B and C exchange theirs. V becomes 1 and the inner neutral mean becomes **−e/6**, mixing +e/3 and −2e/3 equally. A booked sequence on the original law can prepare the same control.

Removing an inner colour tip to a spare vacancy changes the direct inner charge to zero. Removing an outer tip changes the outer charge to −2e/3. The [removal records](readings.json) also cover each weak stock and probe in the first layout of each survey. They move the stock after the neutral reading, using a vacancy in place of the proposed neutral replacement. This tests the dependence of the charge cuts on each contribution. The source preparation and the identity of physical light quarks require separate tests.

## Resolving individual sites

Each anchor weights every charge by its squared shortest enrolled path length. Average over the stated anchors. This defines a finite signed moment. Grouped readings assign the total of each three-site aperture to its central holder. The resolved reader uses the nine individual charges. For 0, 4 and 9, the grouped moment about three anchors is −23/18. The fully resolved moment about nine anchors is +11/54. Units are elementary charge times squared link count. [Follow-up design](RESOLUTION.md) · [Exact sign tests](resolution.json)

| Range anchors | Charge readings | Level 1 layouts with negative mean | Level 202 layouts with negative mean |
|---|---|---:|---:|
| Three | Three groups | 537 of 537 | 14 of 14 |
| Nine | Three groups | 537 of 537 | 14 of 14 |
| Three | Nine sites | 49 of 537 | 2 of 14 |
| Nine | Nine sites | 18 of 537 | 0 of 14 |

In every remaining case the sign is positive on the direct preparation. A stronger test covers **every doublet with a dark common port** under the same comparison. If a, b and c are the moments with the sole upper at A, B and C, the [weak-current proof](../../../particles/standard_model/quark_flavour/WeakCurrent.lean) restricts the three amplitudes to (x,y,−x−y) per common record. The moment has numerator a|x|² + b|y|² + c|x+y|². The two diagonal terms a+c, b+c and determinant (a+c)(b+c)−c² test nonnegativity exactly. The [finite calculation](resolution.py) gives a negative witness wherever that test fails. The [proof](Profile.lean) checks the square completion on integer inputs, extending to real and imaginary parts by scaling and continuity. With nine anchors and nine readings, no such doublet gives a negative moment on 519 Level 1 layouts or on any of the 14 surveyed Level 202 layouts.

A five-link survey contains all target and probe contacts. The initial check required even the probe's outside neighbours to have no exits and returned no layouts. The [boundary check](test_profile.py) verifies that leaving this survey and returning would require at least one more link than the measured path for every pair of target sites. The path counts therefore suffice for this comparison. Conversion to a physical momentum-transfer scale is open.

## What a weighing can establish

On the same total inventory, sum the squared electric readings in thirds divided by 18. Use the minimum-gradient initial field on the complete sphere and an interior tree field on the Level 202 survey. The difference of the two conditional means comes entirely from CP. Its neutral reading x becomes x+3 on the charged copy. The difference in work is therefore [x² − (x+3)²]/18. Adding a common circulation of k thirds changes it by −k/3 without changing a single cut charge. The first Level 202 loop gives +1/2, −1/2 and −3/2 at k = −3, 0 and +3. Even without the loop, changing the starting orientations reverses the sign on 193 of 537 complete-sphere layouts. Removing the CP work leaves zero on every layout.

**OW-14 is Open.** The charge comparison establishes a property of three grouped regions on two commissioned repairs. The grade requires identifying the nucleons, establishing the physical spatial reader and comparing their rest energies with the reference removed. A common charge dictionary, a collective weak response and a difference in the work of an external probe do not settle those questions.

## Reproduction

From the RER root with the Large Defect Collider in the sibling directory, the offline replay uses the deposited surveys. Add `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"` to the first command to check the mounted release. Both paths run the Collider material columns. The local designs and receipts are exploratory, with no upstream registration.

```sh
P=model.candidate_laws.reciprocal_seam.openwave.row_14.partner_profile
python3 -B -m "$P.measure"
python3 -B -m "$P.resolution"
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_14/partner_profile
(cd Lean && lean ../model/candidate_laws/reciprocal_seam/openwave/row_14/partner_profile/Profile.lean)
```
