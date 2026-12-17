# Four bearings on A’s guide clock

**A records six cross-axis ranges using three frequency splits.** The inferred unit Gram has three resolved eigenvalues. A separate material survey and the four active half echoes predict all six ranges within .000013 sweeps at simulation precision. The conservative survey uncertainty is .0251 sweeps.

[Terminal signs](cut_axes_signs.json) · [Reader](cut_axes.py) · [Receipt](cut_axes.json) · [Independent checks](test_cut_axes.py) · [Finite identities](CutAxes.lean)

## 2a · What changes at the taps?

Use the [two polarized guides](cut_carrier.md) with the same A release, tap groups, measured signs and clock. Each sweep takes two continuing writes at A. The associated launch group 4077605815 is identified by [release 20261203-electric-seams-v1](../../openwave/slice202/receipts/level202-r13952/manifest.json), run `level202-r13952`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups on the supplied apparatus. Assign C, D, F and G to material ports 0, 1, 5 and 8. The correspondence is supplied. Before any geometry enters the reader, make the following comparisons.

**One material intervention.** At each stop freeze the incoming guide. Apply terminal [booked pulse pairs](../../charts.py) to the chosen tap. A positive π/6 pulse on the selected port and a negative one on its antipode make a real rotation R on the three equal-charge colours. Use these colours in cyclic order as blank, mark and spare. Give the spare a fair sign when reading Y. Place each quadrature on Y by a common launch phase, including the phase of the randomly selected tap. The launch weights and difference on the second path remain those of the polarized pilot. Terminal bookings are outside the measured flight.

For incoming marked amplitude z the off-diagonal element between mark and blank is z/2. The imaginary antisymmetric component is supported on that pair. After a real rotation U the same Y component is multiplied by the corresponding principal minor. This equals the complementary diagonal element since U is a proper rotation. Uniform choice of the three cyclic assignments gives the original signed mean times tr(U)/3.

**Measure the change of basis.** For ports i,k use U=Rᵢ⁻ᵃ Rₖᵇ at all 144 settings a,b=0,…,11. Only the first guide at C, sweep 50, calibrates the multiplier. Project its two signed quadratures onto the unturned pilot and divide by its squared norm. The resulting multipliers predict both guides at A, B, C, D, F and G at their respective stops within 4×10⁻¹⁵. Keeping just one cyclic placement changes a prediction by .27998 in signed mean.

Let Πₘ(i) be the three spectral projectors for phases mπ/6 with m=−1,0,1. Fourier inversion of the measured multipliers gives

    Wᵢₖ(m,n) = tr[Πₘ(i) Πₙ(k)] / 3.

These nonnegative weights have uniform marginals. The measurement needs no angular input. The independent calculation from the registered projectors checks each weight. The three-colour tap and the two independent port settings are supplied equipment. There is no simultaneous reading of two incompatible projections on one copy.

**Handedness.** In matrix product order C,D,F the normalized trace is .57989952. Reversing gives .52260315. Put c=cos(π/12), s=sin(π/12), and let S be the sum of the three pair cosines. Set h=c³−cs²S. Multiplying the three unit rotation quaternions gives scalar parts x=h±s³ det(C,D,F). The normalized traces (4x²−1)/3 therefore differ by 16hs³ det(C,D,F)/3. The C,D,F volume is +.7608452 in the chosen convention. Reversing all port orientations preserves every pairwise comparison and exchanges the word readings. All four measured squared volumes agree with the corresponding Gram determinants.

## 2b · Which ranges follow on the finite comparison?

Use N=64 sweeps per unit of delay. Keep the upper detunings on both pilots as in the [single-axis experiment](cut_carrier.md). Normalize each complex transmission by its home spectrum. Use the first guide with positive polarization and the second with negative. At scaled total detuning p the two inputs to arm i are p(1+μₘ)/2 and p(1−μₘ)/2. Let fᵢ(p,m) denote their product.

**Which split?** At the single-axis spectral edge the normalized difference of the two detunings is uniform on [−1,1], with second moment 1/3. Approximate it by equally weighted, ordered, symmetric labels −a, 0, a. Preserving this one measured-channel normalization requires 2a²/3=1/3, fixing μₘ=m/√2 in this class. No cross range is used. A measures

    Cᵢₖ(p) = Σₘₙ Wᵢₖ(m,n) conjugate[fᵢ(p,m)] fₖ(p,n).

In the exact guide put rᵢ=√2 dᵢ/N for shift dᵢ in pairs. The density formula gives fᵢ(0,m)=1, fᵢ′(0,m)=i rᵢμₘ and fᵢ″(0,m)=−rᵢ²μₘ². The correction to the phase begins at cubic order and the correction to the sine weight at quadratic order. The normalized trace of the spin generators gives 3 Σ Wᵢₖ μₘμₙ=gᵢₖ, the cosine of the two rotation axes. This identity follows by rotational invariance and the measured second-moment convention. Consequently

    −3 Re Cᵢₖ″(0) = rᵢ² + rₖ² − 2gᵢₖ rᵢ rₖ.

For the finite reading differentiate the actual tapered sign sums through 770 sweeps at the band edge. Take the square root and multiply by N. The reader first recovers the four radii with home response 1, then the six cross ranges. Neither the shift lengths nor the angular calibration enter that derivative.

| Arms | Range from signed curvature, sweeps | Independent survey and half echoes |
|---|---:|---:|
| CD | 83.724613 | 83.724625 |
| CF | 124.737874 | 124.737878 |
| CG | 209.806426 | 209.806431 |
| DF | 127.865906 | 127.865912 |
| DG | 164.813924 | 164.813918 |
| FG | 275.314375 | 275.314377 |

The second column gives the unit Gram eigenvalues approximately 0, .552786, 1.447214 and 2 together with the measured radii. The independent checks use the [all-open stock counts](sky_orient_tapes.json) in the [slow band](compass_map.py) and the [four tagged returns](cut_flight.json). The measured stock directions are normalized before the comparison. The reader keeps their actual pair products without snapping to the exact port Gram.

### Refining the full waveform

Three splits suffice for the second derivative. For integer j≥1 use M=2j+1 labels m=−j,…,j and μₘ=m/√(j(j+1)). At each setting of normalized trace t replace t by

    [1+2 Σₗ₌₁ʲ cos(l θ)] / M,    cos θ=(3t−1)/2.

These are the normalized characters of the rotations at spin j. For j>5 use the exact three-mode interpolation of the initial trace in each argument before evaluating this polynomial on an M by M grid. This avoids aliasing. Fourier inversion gives the corresponding normalized traces of products of spectral projections. This step processes measured signs. It supplies no experimental spin-j stock. At fixed p the comparisons on all arms form a positive Gram matrix of operators Σₘ fᵢ(p,m) Πₘ(i) in the normalized trace inner product in the exact rotation model.

In the guide scaling limit the operators become rotations with angles a=prᵢ/√(j(j+1)) and b=prₖ/√(j(j+1)). For the inverse first rotation followed by the second, cos(θ/2)=cos(a/2)cos(b/2)+gᵢₖ sin(a/2)sin(b/2). Thus √(j(j+1)) θ tends to p times the cross range. The normalized character sin(Mθ/2)/(M sin(θ/2)) tends to sinc at that argument. Its magnitude is at most one, so Gaussian integration also converges.

Restore the measured mean local density across the splits, using π² times the product as in the polarized reading. The negative imaginary part for a translated unit Gaussian is compared over all 771 shifts with the predicted difference of Gaussians at the independent range. The largest error in units of peak height is .6691, .02624, .002680 and .000640 for j=1,5,16,32. All six peak bins agree at 32. Pairing the same split with itself on every arm preserves the separate radial measurements. It misses all six cross profiles by more than .49 peak units.

**Scope.** A can compare these four assigned directions and six cross ranges on one clock. The radial signals, terminal rotations and independent stock counts come from separate copies. The addressing, clock correspondence, split rule and character evaluation are prepared. Direct flight between the remote stations, independent identification with moving bodies and a common proper time require additional records.

### Resolution

Allow 10⁻¹² per sign probability. The normalized trace error is at most 4√2 times that tolerance divided by the norm of the C pilot, below 1.9×10⁻¹¹. Bound the rth derivative error of each pilot spectrum by summing the absolute lag weights times |n/N|ʳ. The reader differentiates the quotient identity by increasing derivative order and divides using the lowered home amplitude. The range error is below .00027 sweeps. The independent normalized stock cosine error is at most 2δ/(1−δ) with δ=.00012 from the stock survey. Propagate through the squared distance, then add both echo errors, giving below .0251 sweeps.

Three-mode Fourier interpolation is a contraction for the root mean square error. The derivative of the normalized character in t is bounded by j(j+1)/2 from the cosine polynomial. Cauchy–Schwarz and Parseval then bound the sum of absolute weight errors by M j(j+1)/2 times the initial trace error. At j=32 this is below 6.51×10⁻⁷. Including pilot and normalization errors gives an absolute profile uncertainty below .000002 for the fixed readout. Quadrature and scaling differences are separate. The [tests](test_cut_axes.py) independently diagonalize the angular operators and repeat the profile calculation with denser spectral and integration grids. Lean checks the finite algebra. The limiting proof is analytical.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/cut_axes_signs.py --rer . --verify
.venv/bin/python -B -m "$m.cut_axes" | cmp - "$d/cut_axes.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_cut_axes.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/CutAxes.lean")
~~~
