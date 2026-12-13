# Does a moving charge pair change its interaction strength with distance?

**An apparent 15.988% increase is accounted for by one extra contact.** Its independently predicted effect on interference also explains the loss of visibility. After correction all three measured separation slopes agree. The proof extends through a whole sweep, even though both fragments spread. [Row 23](../row_23/README.md) remains open.

[Calculation](running.py) · [Readings](running.json) · [Controls](test_running.py) · [Earlier separation test](GAP.md) · [Local charge detector](PRICE.md)

## A fixed source and receiver

Use the [registered tree release](../../SPEC.md) on the same [457 holders](../local_energy/BINDING.md), with zero exterior field and no face evolution. Prepare six consecutive labels (1,2,3,5,4,1) starting at path index 347−D and four (2,3,5,4) starting at 353. All other seats are vacant. The outward electric readings across the empty gap are +1 in thirds on the left and −1 on the right. This is a sharp preparation of the same inventory and cut charge measured in the local interference comparison. It is a different choice of internal order.

D counts vacant seats at launch. The distance between the initially facing occupants is D+1 enrolled links. The chain of paired records fixes this ruler independently of the phase measurement. It supplies no length in metres. Distances 38, 103, 255 and 285 give matching contact histories around both fragments through seven counts. These are all the matches to the selected reference D = 38 among 12 through 329. The search used the enrolled priorities. The two larger settings enter no fit.

Use a coherent choice between 38 and D. On fresh trials stop at matched counts 1, 6, 7 and 8. Return the moving left fragment to the reference window by controlled full swaps, carrying the electric writes. Include every reachable location from offset −2 through 7 relative to its launch. Routing the entire window avoids identifying any member in flight. Empty parts of the path can be permuted freely. The right fragment stays in the same window. At 1557804372, the near end of the right block, compare the returned control in two phase settings. The two positive frequencies are (1+Re Z)/2 and (1+Im Z)/2, where Z is the overlap of the reference with the rerouted alternative.

This supplies coherent routing, a phase reference and release alignment. Require identical routing phases or independent subtraction against a zero-duration comparison, no retained route information and no unmeasured phase drift with duration. Staging and readout work are external. Each count is a continuing record of a participating observer. No instantaneous transfer of the returned control is assumed.

## Why the separation price survives motion

At each visit enlarge the possible occupied interval on each side by exactly the outward bonds that can act on its current boundary. This is a support bound. Even through count eight the left support is inside offsets −2 through 7 and the right inside −1 through 5. In particular there is a permanently vacant middle interval. A pair of vacancies exchanges identically and the registered release cannot create a stock there.

**General finite implication.** Suppose two placements on a path have matching contact lists on those expanding supports, with the same order, counts and exterior. Hold the charge F of the left component fixed and the total at zero. Identify corresponding words by translating each moving window. Every active swap then has the same action including its electric write. Local cuts have identical fields by prefix balance. Only the number of intervening cuts differs. Every one of the additional cuts reads F. Hence for a placement difference m the two generators on each reachable input block differ by χ m F² times the identity, χ = 1/108.

The statement holds throughout a matching exponential because the active bonds are disjoint and each exchanged word is included in the expanded support. Induction through the visits gives the overlap

    Z_D(t) = exp(−i t χ (D−38) F²).

No approximation about a rigid fragment is used. The argument also permits coherent internal rearrangements in a fixed F sector. It stops when the supports meet, different services reach them or charges are added inside the interval. Mixtures of cut charges require the separate sector comparison in [GAP](GAP.md).

## Calibrate one length and test the others

Measure the separation price per added link and per count from the two quadratures,

    h_D(t) = −arg[Z_D(t)/Z_D(t−1)] / (D−38),     Z_D(0) = 1.

Use F = 1 throughout and restrict the per-count phase increment to (−π,π). All predicted increments here satisfy this restriction. The first reading at 103 gives h₁₀₃(1) = .00925925926, agreeing with the [independent bridge calibration](../local_energy/BRANCH.md). Divide by this measured reference to obtain dimensionless slopes. Each entry compares separate terminal copies, with no intermediate detector.

| D | Count 1 | Count 7 | Count 8 raw | Visibility at 8 | Count 8 corrected |
|---:|---:|---:|---:|---:|---:|
| 103 | 1 | 1 | 1 | 1 | 1 |
| 255 | 1 | 1 | 1.159881 | .790772 | 1 |
| 285 | 1 | 1 | 1 | 1 | 1 |

The direct calculation keeps the coherent words in both moving windows and all intervening electric prices. The overlap predictions agree to 10⁻¹¹ numerically. The measured slope is a finite difference of the separation energy. A common offset and contributions confined below the shortest distance cancel in this comparison.

## Predict the change of visibility

Only D = 255 adds the contact between offsets −2 and −1 on the eighth visit. The latter seat could acquire a colour on count three. The first three labels at launch are colours, so their exchanges do not change the charge reaching this edge. The colour moves into a vacancy against field zero and writes one. Its probability of being at −1 just before the new contact is p = .499996272, independently predicted from 16–12. No other visit changes it in between.

At the extra visit, an empty input leaves unit relative amplitude. For an occupied input the branch moving farther left ends orthogonal to the reference. Only the stay amplitude remains. Using the [two-word generator](../../SPEC.md#the-local-comparison) relative to the held electric phase,

    d = χ/2,   w = √(g²+d²),   g = π/4,
    a = exp(−i(g+d)) [cos w + i d sin(w)/w],
    c = 1−p+p a = .750318842 − .249682622 i.

The two input sectors are separated by the untouched reference load at −1. Divide the measured eighth overlap by c before reading the slope. Its magnitude and phase are predicted without either eighth-count quadrature. A local transfer accounts for both discrepancies. No adjustment of the detector or interaction coefficient was needed.

## What change could the detector resolve?

With absolute errors ε = 10⁻⁵ in each positive frequency on the first visit and nominal unit visibility, the complex error is at most 2√2 ε. The maximum angle error is δ = arcsin(2√2 ε). For m = D−38, the error about one in the ratio of slopes is bounded by

    (δ/m + δ/65) / (h₁₀₃(1) − δ/65).

At 285 this is below .00005937. It covers frequency uncertainty with the launch, branch, visibility model and phase reference fixed. No such sampling accuracy is assumed of a laboratory.

As a sensitivity control, add a fractional increase b in price per link beyond D = 113, the earlier gap setting. This adds χ b max(0,D−113) per count to the comparison. The first 285 ratio becomes 1 + 172b/247. A planted 1% increase gives **1.006964**. Under this specific family and the same phase branch, the nominal readings with the stated errors imply |b| < .00008526. Without the branch restriction a further π per post-threshold link gives identical readings at all integer counts here, since the tested post-threshold lengths are even.

The threshold 113 is a detector control. The law has supplied no independently identified lightest charged excitation whose rest scale predicts it. The separated supports and matching conditions explain why this experiment returns a constant slope. Overlapping charged supports, a polarizable intervening medium or a joint treatment of transverse radiation would require their own comparisons. No intrinsic running or physical onset is established by the raw change.

## Replay

New simulations on `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The independent Level 1 calibration uses release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From RER omit `--mounted` for the deposited sources.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.running --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_running.py
