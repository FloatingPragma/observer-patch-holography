# Static electric weighing on the Level 202 candidate wiring

A charged stock writes a current when it crosses an enrolled seam. How much electric energy must remain if the two endpoints keep that charge difference while every freely adjustable circulation is allowed to relax? On the three actual −e source transfers the answer differs slightly from one preparation to the next. Even allowing arbitrary wiring outside the surveyed region, the largest reading is between **1.03092 and 1.03295** times the smallest. The three have identical freshly loaded one-link energy, ½ in the electric meter's units. The difference in their minimum energies comes from the other enrolled routes through which field lines can pass. [Exact rational bounds](static-field.json) · [Replay and witness construction](static_field.py) · [Source, charge and stock controls](README.md)

## Which records enter

The source and receiving observer determine their opposite endpoint charge changes in thirds of e. Each owner in the survey checks its enrolled contacts against its neighbour's reciprocal slot and opposite flux. The measured wiring and differences specify a neutral divergence vector \(q\). Adopt the registered quadratic electric meter and minimize over this one charge contrast,

\[
 U_*(q)=\frac1{18}\min_{D f=q}\sum_e f_e^2 .
\]

Here \(D\) is signed owner–seam incidence, and each undirected seam is counted once. This quantity belongs to the *difference field*. If the original field was already nonzero, changing the actual energy also includes its cross term with the difference field. Preparing an extra circulation costs additional energy. The optimum describes the achievable static longitudinal sector when all circulation differences can be discharged. This calculation derives the figure from the native observers' measured bookings. It does not simulate spontaneous cooling of a catalogue item. [Registered material and field construction](../../../SPEC.md)

The radius-7,904 manifest and its SHA-256 are checked against the [addressed recoil receipt](readings.json). Starting from each source and return, read the neighbourhoods out to 4, 8, 16 and 32 enrolled contacts. Each shell counts bookings away from the named source and detector; the exponent is no assumed proper radius. Stop at every nonreporting or unknown boundary even when the nominal survey reaches further. At 32 contacts every unit-charge transfer has disjoint energy bounds from the other two.

| Physical preparation on the released chart | Enclosed interval for static electric work |
| --- | ---: |
| Neutral issuer 79044312035368, across its enrolled gate | 0 |
| −e issuer 79044382025234, 25873610 → 25873611 | [0.3356375, 0.3361700] |
| −e issuer 79044422312126, 33133998 → 33133999 | [0.3465658, 0.3466953] |
| −e issuer 79044641276783, 42033214 → 42033216 | [0.3377153, 0.3383612] |
| Inside lower path, exchange rows 40 and 228 | [0.6869692, 0.6879260] |
| Inside upper path, exchange rows 52 and 20 | [0.0402009, 0.0402628] |
| Colour constituent leaves via rows 248 and 251 | [0.0428757, 0.0429454] |
| Two weak members exchange across shared seam 52–40 | [0.3452961, 0.3455063] |

For the last row the physically booked exchange lowers the sharp field energy by ½. The table bounds the squared norm of the *minimum inter-word difference field*. Its value is positive whichever direction is booked. This accounts for the difference in meaning between a signed work release and a squared-norm weighing. [Original signed work, inverse, and independent phase reading](README.md#swapping-the-two-complete-paths-charge-assignments)

A simple bound applies throughout the entire release to this particular weighing. For one unit of current added across a single enrolled edge, taking that edge alone costs squared norm one. At the injecting owner there are at most three incident gateways. Cauchy–Schwarz bounds the sum of squared incident flows below by 1/3. Therefore for moving one whole electron charge across any one enrolled gateway the minimum electric energy lies between **1/6 and 1/2** field units, including every exterior completion with at most three gateways at that owner. If the two endpoints share only their named edge and each has at most two other gateways, shorting every other site together strengthens the lower resistance to 1/2. The two endpoint-to-shorted-exterior conductances are each at most two. In series they conduct at most one, in parallel with the direct unit conductor. The electric-energy interval in this case is **[1/4, 1/2]**. A common electron mass calibration could at most give a factor of three between any two such readings, even before applying the sharper measured intervals above. This constrains the one-unit, one-link rule. Composite binding, longer paths and freely propagating branches measure different quantities.

## Complete charge patterns and the return electrode

A nonzero net charge requires a return for a closed finite electric comparison. Take the entire lower path at rows 40, 228, 248 with measured charges (−3,+1,+1) thirds and the upper at rows 52, 20, 200 with (0,+1,+1). Add exactly the opposite of each group's charge at a common electrode. The two tested electrode positions are native members of the surveyed network. Assigning a compensating current there is an explicit electrical test-standard preparation. The archive supplies the original charges and bonds. It supplies no free multi-stock transfer producing those compensating charges. Both comparisons are therefore conditional work estimates for whole named charge patterns.

| Return row | Lower path | Upper path | Both paths together |
| --- | ---: | ---: | ---: |
| 251 | [0.40853, 0.41056] | [0.25838, 0.25926] | [0.37186, 0.37260] |
| 23 | [0.33847, 0.33947] | [0.19515, 0.19581] | [0.41030, 0.41188] |

With return 251 the connected electric work of the group, obtained by subtracting the two single-path values, lies between −0.29796 and −0.29433 field units. With return 23 it lies between −0.12498 and −0.12174. The shared electric field and the placement of the return both matter. Assigning either of these controlled group energies to a single free quark would require an independent binding and return-work subtraction.

## Why an unmeasured exterior cannot undo the bounds

For an upper bound, the program produces a current on the surveyed seams and routes its rounding residuals along a spanning tree. Its integer divergence is checked exactly against \(10^8 q\) at *every* site. Extend this normalized flow by zero elsewhere. It remains admissible irrespective of exterior conductances, so its squared norm divided by 18 bounds the global minimum above.

For a lower bound, assign an integer voltage \(v_i\) to each surveyed station with zero on every exposed frontier. Extend zero to every unmeasured point. For *any* globally admissible flow, summation by parts gives \(q\cdot v=f\cdot D^Tv\). Cauchy–Schwarz gives \(U_*\ge (q\cdot v)^2/(18\|D^Tv\|^2)\). No exterior edge contributes because it joins two points at identical voltage. The sparse wired and insulated problems give good approximations for constructing these two witnesses. The bounds themselves use integer arithmetic and exact fractions. Their displayed widths reflect unsurveyed wiring and witness slack, with zero sampling assumption about the exterior.

Reproduce from the RER root with the release mounted:

```sh
.venv/bin/python -B model/candidate_laws/reciprocal_seam/openwave/row_02/recoil_aperture/static_field.py "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904"
```
