# Where can an observer read one sign?

**One marked colour carries a sign that only a comparison reveals.** On a 7 × 8 × 7 set of choices, 182 products on four side faces determine all 392 products, including the sign of a hidden preparation. The observers recover a three-dimensional distance for aligned placements. A direct check after free release shows where that distance ceases to work.

[Spacetime paper, N.15–N.18](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=135) · [Local identities](Fringes.lean) · [Boundary proof](SideSigns.lean) · [Five-point test](FreeRanges.lean) · [Positions and controls](fringecheck.json) · [Clocks, echoes and de Sitter](CAP_ECHO.md)

## 2a · Which readings identify a position?

Use release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [survey](slice.json) gives 16,608 holders and their contacts near observer 0, offset 1597151118. Its neighbour is 1597151106. The registration, including [two disjoint leaf contacts per free trial](meeting_source.json), comes from the archive. The detector trials below are simulated follow-ups. The routes, matched preparations, apertures and reference stations were selected after inspecting coverage. Each participant counts its own continuing writes under [the law](../../SPEC.md#which-clock-and-which-order). Copy labels, common release and correspondence of the writes are supplied. The counts give no elapsed seconds.

Supply a single at each participating holder, the same compensating exterior throughout and one colour 2 among colours 1. The two colours have the same charge. The sign η chooses the location of the mark at 1597151110 (+) or 1597151116 (−). One free visit gives the two locations relative amplitude iη. Route the alternatives to 1597152270 and 1597158414 by 45 and 40 full exchanges. From there use the [earlier routes](DESTINATIONS.md) as bookings only. No observation of the occupied alternative occurs along the route. Counting from this launch, at most 32 matched writes reach all 11,778 returning choices.

The first team reads X on 589 holders on the lower side and Y on 588 on the upper side. These are supplied colour analysers with one phase convention. On separate copies the second team uses Y and X. Each holder writes a fair sign. At the two occupied alternatives L and R the product is η for the first team and −η for the second. A complete list of m signs has probability 2⁻ᵐ(1+ηLR) in the first setting. Every wrong pair is fair conditional on the input. XX loses all sign information. [Local records](fringes.json.gz) · [Reconstruction](fringes.py) · [Checks](test_fringes.py)

### Four side faces

At a fixed axial index use i = 0…M and j = 0…N. A single holder gives **one** result on each trial, reused wherever that holder occurs. The array of products on that copy is Cᵢⱼ = L(i−j) R(i+j), up to fixed label offsets. The product of the horizontal neighbours equals the product of the vertical neighbours. Treat a minus as one bit and solve these equations by addition modulo two.

The section has 2(M+N) independent binary comparisons before fixing the launch sign. Its four edges leave gcd(M,N)−1 free bits. [N.16](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=136) gives the count. [Lean](SideSigns.lean) proves uniqueness for coprime interval counts and a square counterexample. Across seven 8 × 7 sections, 196 holders give 182 side products. They determine 210 further products, including 150 strictly interior to the box. The two end faces need no additional data. In a 7 × 7 crop each interior product can be flipped without altering any edge. Five additional comparisons on row i = 1, j = 1…5 restore the section.

[Both teams](side_signs.json.gz) located each of the 392 preparations using 63 disclosed signs and recovered the next sign. The [solver](side_signs.py) checks 9,834,496 reconstructed bits per team against the direct hashes. Shifting every other side tape by one copy preserves each separate count and loses the unique match in 301 trials per team. The [independent test](test_side_signs.py) cancels common factors along paths. The full set of 11,778 placements has only 1,148 independent products on a shot. The count of boundary products grows as area under common scaling. The comparison reuses outcomes and assumes access to them. It establishes neither 392 independent local degrees of freedom nor detectors confined to a physical boundary.

## 2b · Which motions do two teams agree on?

Use the [rank-three slow band](ENDS.md) to calibrate ranges separately at the two ends. At a return both alternatives have the same axial count p, with transverse counts y−z and y+z. Average their corresponding squared distances. With b² = (1+1/√5)/2 this gives D² = b²[3(Δp)²+(Δy)²+(Δz)²]. The measured box has (p,y,z) = 2(ℓ,m,n) with ℓ from −1 to 5, m from −5 to 2 and n from 11 to 17. After changing origins the first two coordinates reverse and the third is preserved. One sighting is on [one of two layers](ONE_COLOUR.md). The extended third coordinate is the extent of the comparison.

* **Bearings from ranges.** For each opposed reference pair report the difference of squared ranges divided by twice their separation. Subtract the first report from every column. The [reader](bearings.py) fits unit directions without their labels. Six opposite pairs determine only five coefficients of the symmetric form. A diagonal fixes the missing mixed term. With references 0, 2388, 1631, 977 the [two fits](bearings.json) agree at the other 11,774 positions within 10⁻⁹. These are projections of measured end ranges. Their identification with independent delays of light is open.
* **Booked motion.** Twelve directions advance 2b in two matched writes. Of the 11,778 origins, 1,176 admit all twelve directions once, 47 twice, two three times and none four times in the survey. At origins 5854 and 10782 the first increments predict stops four and six. [The receiver](beams.json) reverses its own chosen routes to bridge 1597172483–1597172482. If l,h indicate a common lower and upper location, the leaf probability is (l+ηh)²/4. Copying which alternative was occupied gives (l+h)/4. Of 864 comparisons, 72 give unit sign contrast, 144 yield probability 1/4 for either sign and 648 give zero. Two receiver settings at squared distance 8b² give 1/4 and zero. Distance predicts the full sign match but leaves part of the detector response undetermined.
* **Free motion after preparation.** Supply two disjoint leaf operations acting as a coherent product, with no booking for two visits. Of [59 releases](sign_release.json), 29 preserve axial alignment and 28 reach a pair on the earlier list. The exception among the aligned returns is 22102. In [five box trials](transfercheck.json) both teams predict the arrivals 1631 → 1265 and 5229 → 6206 and read 64 new signs at each from the perimeters of two receiving sections. One changes z by one at fixed y and the other changes y by one at fixed z. Both change axial count and layer. The other three have no complete pair in this aperture. [Reader](sign_release.py) · [Independent tensor and aperture tests](test_sign_release.py)
* **Opening the aperture.** [New records](free_ranges.json.gz) at 28 lower and 27 upper holders recover all 59 placements and the last sign in each team. Let p be the mean axial count and a half the difference. The squared range acquires 3b²(Δa)². Dropping this term changes 1,094 of 1,711 ranges. The [five reference arrivals](freecheck.json) give a Gram determinant of 36 in b units, excluding a Euclidean three-frame for this range. [Five ranges](free_ranges.py) to each other arrival predict 1,431 pair ranges of the second team. [Checks](test_free_ranges.py) include trying every terminal pair. An internal axial difference can account for the extra reading. Independent clocks and light must decide the spatial metric.

### Calibration and errors

The sign lists are reproducible SHAKE-256 samples of exact ideal probability laws. With independent fair outcomes for a wrong pair the false match probability on m pilots is 2⁻ᵐ. The sums over wrong matches per team are bounded by 11778(589×588−1)/2⁶⁴ for the route survey, 392×391/2⁶³ for the sides and 59(28×27−1)/2⁶³ for the free survey. No independence between candidate matches is needed. These bounds are for the ideal experiment. A wrong pilot can spoil exact matching. At known position a reconstructed bit uses at most eleven side products, giving at most 11ε error if each has error probability at most ε. For the leaf contrast, separate probabilities accurate to less than 1/4 distinguish contrasts one and zero at threshold 1/2.

The two aligned position calculations differ by at most 5.72×10⁻¹³ length units and the velocity estimates by less than 10⁻¹⁰ per write. These are numerical checks. With exact references, position error below half the minimum spacing √2 b suffices for nearest-position identification. N.18 gives the five-point obstruction even with error below b²/49 per squared range. A noise model for the physical analysers and a shared proper-time scale remain open.

### Replay from the repository root

Only the first command after setting the module needs the mounted archive. The five Collider checks read the sibling repository. The other readers use the retained data.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.slice" --verify
for f in fringes side_signs beams sign_release free_ranges
do
  .venv/bin/python -B "../large-defect-collider/science/paired_space/$f.py" --verify || exit 1
done
for f in fringes bearings sign_release free_ranges
do
  .venv/bin/python -B -m "$m.$f" || exit 1
done
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_fringes" "$m.test_side_signs" "$m.test_sign_release" "$m.test_free_ranges" "$m.test_cap_echo"
(cd Lean && lake build Mathlib.LinearAlgebra.Matrix.Rank Mathlib.LinearAlgebra.Matrix.Notation && for f in SideSigns Fringes FreeRanges CapEcho
do
  lake env lean "../model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/$f.lean" || exit 1
done)
```
