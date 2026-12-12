# Free field signals on the Level 202 aperture

Near and Far each resolve **25 distinct frequencies** from their first 54 increments. Both predict all 2,946 later increments exactly. The instrument resolves two more frequencies with 27 linearly independent calibration pulses. Holding the six strict formation seams fixed and varying only the electric shot cannot launch either one. Changing two initial loads at the same enrolled contacts launches **all 27 in one trial**. Across all permitted sharp load preparations with this enrollment, exactly eight sets of changing frequencies can occur.

[Design](DESIGN.md) · [Frequency catalogue and receipts](modes.json) · [Readout and checks](modes.py) · [Opening alternatives](preparations.py) · [Detector locations and calibration](../field/README.md)

This is an exact result for 27 enrolled faces and 193 seams in a compact chart of the radius-3,000 cut. The [electric step](../../../SPEC.md#electric-seams) has no further source here. The cohort is parked, exterior face currents are closed and the opening magnetic reading is zero. Boundary modes can pass this test. The 25 frequencies do not count particles. Extending this conclusion to a particle spectrum requires identifying the same excitation across preparations and apertures, establishing free propagation and measuring dispersion on calibrated observer clocks. The field sample number gives order only. No rest mass or cosmological date follows.

## From reciprocal records to frequencies

At each sample Near (1597173408 → 1597173411) and Far (1597173328 → 1597173456) compare opposite outward readings in e/3. Addresses are offsets. Define Wₜ = 9ᵗ(Eₜ − Eₜ₋₁), with W₀ = 0. For the oriented seam-by-face matrix C, S = CᵀC and qₜ = 9ᵗ Bₜ/3 the registered step gives

    Wₜ = C qₜ
    q₀ = 0,  q₁ = −Cᵀ E₀
    qₜ₊₁ = (18I − S) qₜ − 81 qₜ₋₁.

Apply the filter (Tw)ₜ = 18wₜ − wₜ₊₁ − 81wₜ₋₁ to one listener's record, resetting the zeroth entry to zero each time. Its first entry after j applications is the corresponding component of C Sʲ q₁. Each listener obtains 54 exact moments independently. Their 27 × 28 Hankel matrices with entries mᵢ₊ⱼ each have pivots 0 through 24. The first dependent column gives the same monic polynomial p of degree 25. Since S is real symmetric, the moments are sums of powers of at most 27 distinct roots weighted by the listener's response. The Vandermonde columns on those distinct roots are independent. Thus the relation kills every root with nonzero weight and the rank counts those roots exactly.

The degree-50 recurrence for W uses (−z)²⁵ p(18 − z − 81/z). Applied to samples 55 through 3,000 it gives zero residual everywhere. Shifting each root of p by one gives 2,946 wrong predictions per listener using the correct earlier readings. This is a split of a known archive. Both partners' signs were checked throughout.

## What the apparatus can distinguish

In the Collider add each column of C to the opening in turn. These 27 closed pulses preserve every owner's net outward sum. The measured first W differences against the parked control give −CS. Inverting 27 independent rows recovers S and reproduces all 193 responses. All 10,422 parked increments across 54 samples agree with the recurrence. Reversing the opening reverses the readings. Blank and frozen controls give no change.

The exact characteristic polynomial χ of the recovered S is (x − 6)(x − 7)p(x), with p irreducible over the rationals. All roots are simple and strictly between 0 and 36. Each λ gives one undamped oscillation with conjugate multipliers exp(±iθ), θ = acos(1 − λ/18) radians per field sample. The opening fixes the phase when B₀ = 0. Allowing arbitrary initial B adds another 27 real coefficients. The constant electric component E₀ − CS⁻¹CᵀE₀ lies in a 166-dimensional kernel, leaving four static degrees of freedom at fixed owner divergences. The [two calibration patterns](../field/README.md#finite-test-of-completeness) at λ = 6 and 7 cancel at both archived listeners. Isolated and Connected together resolve the full 27.

In the receipt, exact polynomial coefficients run from highest power to constant. Rational intervals isolate the roots. Display values are rounded. For v = CᵀE₀ the numerator rᵥ(x) = vᵀ adj(xI − S) v tests opening support. For a detector or source use its transposed row of C instead. At a simple root, rᵥ(λ)/χ′(λ) is the squared norm of the corresponding projection of v. Polynomial gcds decide every zero exactly. Divide by λ and the squared norm of CS⁻¹v to obtain `opening_share`, the share of changing electric opening squared norm. This normalization gives no energy calibration.

## All sharp openings at these services

The [electric kernel](../../../coupled/electric_run.cpp) assigns zero transfer at quiet contacts and two alternatives at each of six strict contacts. The verified native rows and an independent implementation of its draw at seed 2026120202 give all 64 combinations by shot 370 inclusive. Shot zero reproduces the deposited opening. These are witnesses to possibility, with no sampling assumption. Only shot zero has the archived 3,000-sample record. The Collider replay of all 64 openings matches the predicted reciprocal increments at every one of the 193 seams through sample 9.

Seams 7 and 31 touch no active face. The other four (71, 114, 130, 163 in zero-based chart order) give independent q₁ contributions. Thus there are **16 distinct increment histories**, four openings per history. One stays constant. Each nonzero q₁ excludes 6 and 7 by direct projection. Its rational minimal polynomial must then be p by irreducibility, so each changing history has all 25 frequencies. Near separates the 16 by sample 8 and Far by sample 9. The receipt groups the first witness shots by identical all-sample increments. Static offsets distinguish openings within each group.

## Can a primary preparation launch both missing frequencies?

Yes. The [changed preparation test](changed.py) uses the same offers, ballots, enrollment, instrument, zero initial B and closed exterior. We vary two sharp loads, leaving the total load unchanged in the joint trial. This is a separate experiment from varying the electric shot. The [receipt](changed.json) gives the actual owner pairs, ports, local service ranks, shots and detected degrees.

| Initial change | New strict contact | Near | Far | Isolated | Connected | Distinct frequencies in union |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Reference | None | 25 | 25 | 0 | 25 | 25 |
| Owner 1597173337 goes from 1 to 0 | 14 at rank 7 | 25 | 25 | 1 | 25 | 26 |
| Owner 1597173435 goes from 1 to 2 | 91 at rank 11 | 25 | 25 | 0 | 26 | 26 |
| Both | 14 and 91 | 25 | 25 | 1 | 26 | 27 |

The [primary guard](../../../SPEC.md#material-repair-and-booked-measurements) only fires on opposite extremes. The first changed owner has no earlier enrolled contact. The second has one, with a single at rank 9. The two target pairs have no cross-contact. Each altered pair therefore reaches its target service as (0, 2) in address order. Both members become singles. No reference strict contact touched those four owners. Later encounters involving their new singles remain quiet. These facts determine the entire change without resampling the schedule.

At shot zero each new seam records −3 in units of e/3. Changing the two singles also changes the initial electric readings at this shot. A separate searched control at shot 829 keeps the two initial sharp charges at 0 and −3 in both the reference and changed preparations. The other owners have identical preparations and draws between those two runs. The six original seam transfers match shot zero, and both added transfers are again −3. These are witnesses of reachability. No rate of occurrence is inferred.

The Collider compares both ends of all 193 seams for 54 increments on each of the four resulting openings. In the joint comparison with the reference, Isolated first differs by −1/3 at sample 1 and Connected by −1/27 at 2. Near and Far also change by −1/19683 at 5 and +1/177147 at 6 respectively. Both remain blind to λ = 6 and 7. Their changes come from the other 25 modes. The least common multiple of the four recovered polynomials equals χ in the joint trial.

A second test selects one enrolled seam at a time. Prepare every other owner as a single and put opposite extremes on that seam. Their order selects a nonzero transfer at shot zero. Only their mutual contact can fire and it leaves two singles. Thus the 193 tested electric openings are exact consequences of these specified loads under the primary rule. In the Collider 122 give changing records and 71 stay constant. The first differences span rank 27 as expected from −CCᵀ acting on a scaled seam basis. This proves access to every changing direction in the linear span. It does not imply arbitrary linear combinations are sharp preparations.

## Which preparations can the measured frequencies identify?

There are **exactly eight possible frequency sets** with sharp primary openings, the same enrollment, zero initial B and this field rule. The upper bound follows because q₁ is integral. Its minimal polynomial over the rationals divides χ. Since S is symmetric and χ has three distinct irreducible factors, this polynomial is the product of a subset of x − 6, x − 7 and p. Its roots are precisely the components present in q₁. The replacement pair together sees every such component. In particular, a sharp opening cannot excite just one of the 25 frequencies belonging to p.

[Eight controlled replays](supports.json) realize the upper bound. Hold the electric shot at 1. Begin with all singles and independently select any combination of three preparations in the table. Replace the selected endpoint loads by the ordered pairs shown, using increasing native address order. The [test](supports.py) verifies that each of the eight endpoints has just its paired neighbour among the eight, so no unintended strict service is possible. Total sharp load is the same in all eight trials.

| Frequencies selected | Chart seams | Initial loads | Opening transfer in e/3 |
| --- | --- | --- | --- |
| λ = 6 | 14 | (2, 0) | +3 |
| λ = 7 | 59 and 86 together | (0, 2) and (2, 0) | −3 and +3 |
| All 25 roots of p | 71 | (0, 2) | −3 |

Every nonempty combination and the empty control reproduce the expected polynomial in 54 increments at the four listeners. With the choices restricted to this table, the full measured frequency set identifies the selected preparations. Counting frequencies alone confuses the two one-frequency cases and the two 26-frequency cases.

For unrestricted sharp preparations λ = 6 forces some nonzero opening transfer on the six seams of face 2. Likewise λ = 7 forces a nonzero signed sum against the second calibration pattern. Either frequency rules out all 64 fixed-contact openings. Neither identifies a unique preparation. Edge 71 alone and the archived opening give precisely the same set of 25 frequencies. All 15 distinct changing histories of the six strict seams share that set, despite their distinguishable signed records. Silence at Near and Far is compatible with the empty set, either exceptional frequency or both.

## Reproduce

Use release `20261203-electric-seams-v1`, run `level202-r3000`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. From this directory run `python -B modes.py --verify`, `python -B changed.py --verify` and `python -B supports.py --verify` with Python 3.12, NumPy 2.3.5, SymPy 1.14.0, mpmath 1.3.0 and Node 25.8.1. The defaults use the [mounted observations](../../../RUNS.md#local-data-and-collider) and neighbouring Collider checkout. Override with `--archive` pointing at the observations directory and `--collider` at the Collider root.
