# Can a second set of taps read the modular displacement?

**Eight short clock comparisons pass. Two longer comparisons fail.** A group of four taps sets a clock from its own colour signs. On fresh launches this group and four other taps record a signed timing response. The three launch observers compare that response with their own words. On every short comparison the clock step they identify contains the prediction from the [six-cut chart](SIX_CUTS.md).

[Tap signs](cut_clock_signs.json) · [Clock calculation](cut_clock.py) · [Receipt](cut_clock.json) · [Finite identities](CutClock.lean) · [Tests](test_cut_clock.py)

## 2a · What the taps read

Use the same [two colour guides](../../openwave/row_28/guide_current.md) as the eight scalar settings. The associated group 4077605815 uses [level202-r13952](../../openwave/slice202/receipts/level202-r13952/manifest.json), seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive identifies the group. The paths, exterior, colour launch and phase reference are supplied. All sign measurements here are simulated terminal probabilities on fresh copies. The guide indices are local to each of two paths, each with 3088 holders.

A comprises taps 1542 through 1545 on each path. B comprises 1546 through 1549. Each sweep writes two continuing records per holder. On one path launch E, on the other D. At every lag from 0 through 770, combine the four X and four Y frequencies at the receiving end with the same weights E and D. Multiply the two complex replies. For calibration use only the return at A. Reserve both transmissions A to B and B to A for the timing reading. A records imaginary return −.5 at lag one. The A to B reading vanishes at lags zero and one and has imaginary part −.0625 at two.

**Which modular action?** For n successive times form the Hermitian Gram Cᵢⱼ=Wᵢ₋ⱼ from A’s measured ordered return, using conjugation for reversed order. For C positive definite, the real span of the n tests is a standard real subspace in its complex span. The associated Tomita operator conjugates coefficients. Its squared norm on z is z* Cᵀ z, so its modular operator is Δ=C⁻¹Cᵀ. This acts on the observer's linear response space. Passing to the full observable algebra requires a separate argument.

Let S=Re C. Diagonalize i Im C relative to S. A mode with eigenvalue w has Δ eigenvalue (1−w)/(1+w). The margins 1−max|w| exceed .000122 and .000035 on 320 and 640 times respectively. Use the action Δ^(it) on real tests. The [independent check](test_cut_clock.py) compares this implementation to a direct matrix logarithm.

**Why two intervals?** On a continuum interval of width L the coordinate x/(L−x) maps to the positive half-line. Its derivative factors preserve the inverse-square current kernel. A half-line dilation by a=e^(−2πt) therefore gives x ↦ ax/[1+(a−1)x/L]. Take a=2−λ on L then b=λ/a on 2L, with 0<λ≤1. The denominator coefficient 2(a−1)+a(b−1) vanishes. The net move is λx and the modular parameters sum to −log(λ)/(2π). The first step goes backwards in modular parameter. All physical waits are nonnegative. This is a test of the continuum interval prediction on finite records. The two modular actions need not form a single flow.

**Timing marker.** Set L=320. Use hᵢ=√s (1−s)² with s=(i+1/2)/L, 0≤i<L. Apply the two finite modular actions to h, extending by zero after the first, and call the result f. The taps can combine the observed signs with these real weights after recording. For d≥0 let I(d) be the imaginary part of the transmission A to B after d sweeps. For d<0 use minus the imaginary transmission from B to A after |d| sweeps. Define

    Rₖ = Σᵢ I(k−i) fᵢ,       −128 ≤ k < 768,
    T(f) = Σₖ (k+1/2)² Rₖ / [2 Σₖ (k+1/2) Rₖ].

Negative labels specify relative order. Neither tap reads a negative wait. For the derivative response of a common current in the continuum, integration by parts gives T(f)=∫x f(x)dx / ∫f(x)dx. Dilation predicts T(f)/T(h)=λ. A common gain cancels. The second and first moments are measured separately. The idle marker here is 109.60993 sweeps. This is a ratio of signed sums, without a positive first-arrival interpretation.

## 2b · Keep the clock scan independent of the geometry

Use a fixed grid of total modular parameters j/1024, j=0,…,100. The [recorded ratios](cut_clock.json) decrease from 1 to .54711. The grid uses no scalar setting or chart input. Three homes 1359201938, 1359201950 and 1359203431 use their [four words](../../openwave/row_28/local_gain.md) on each preparation to recover m. For a pair j to i ask which adjacent scan readings straddle mᵢ/mⱼ. Compare the two ends to the independent chart prediction −log(uᵢ/uⱼ)/(2π), where u comes from the normalized Lorentz Gram. Both charts and incoming fields give the same brackets. The chart and word records share the supplied delay prescription.

For these pairs the delay vectors r admit a translation b with (rᵢ+b)/mᵢ=(rⱼ+b)/mⱼ. Its common ratio has norm below .708. Thus the comparison in each case can refer to a stationary ray for a suitable centre. The choices of centre can differ from pair to pair. Only cuts 7, 4 and 0 are central in the original settings up to calibration error.

| Cuts | Predicted modular parameter, field 0 and basis 01234 | Grid endpoints in units of 1/1024 |
|---|---:|---:|
| 7 to 6 | .019921 | 20, 21 |
| 6 to 5 | .022776 | 23, 24 |
| 5 to 4 | .026590 | 27, 28 |
| 4 to 3 | .031940 | 32, 33 |
| 3 to 2 | .040001 | 40, 41 |
| 2 to 1 | .053555 | 54, 55 |
| 1 to 0 | .081303 | 83, 84 |
| 7 to 4 | .069287 | 70, 71 |

At the predicted parameters the absolute error in the timing ratio is below .0018. Using the outer interval alone misses by more than .038. Reversing the modular phase convention misses by more than .23. This tests relative handedness at fixed operator order.

**Where it fails.** For 4 to 0 the ratio is .35202 against .27271. For 7 to 0 it is .28755 against .17645. These are direct tests beyond the grid. Multiplying the seven ratios from fresh preparations gives .17621. A chain of short comparisons with resets has a different experimental meaning from one long comparison. Both tests concern the marked response of the guides. They do not identify an autonomous trajectory of the three launch observers, a physical light ray or a universal measure of proper time.

**Error accounting.** At fixed modular calibration and chart, allow 10⁻⁹ on each launch word probability and 10⁻¹² on each transmission sign probability. The absolute row sum of the inverse word calibration bounds the m error. With ε per sign, the two complex amplitudes have errors at most 4ε and 4√2 ε. Expand the product, propagate through both absolute moment sums and divide using the lower bound on the denominator magnitude. The resulting grid error is below .00000037, the word ratio error below .000006.

The [calibration test](test_cut_clock.py) also allows 10⁻¹⁵ per return probability at A. Put K=S^(−1/2)(i Im C)S^(−1/2). Bound both perturbations, of the metric I and of K in this basis, by ρ equal to twice the sum of the lag errors divided by the smallest eigenvalue of S. Put B=(I+δS)^(1/2). Replacing K by B⁻¹(K+δK)B⁻¹ costs at most z=2ρ/(1−ρ) in operator norm. This follows by expanding the product with ‖B⁻¹‖≤1/√(1−ρ). For g=1−‖K‖, changing each log(I±K) costs at most z/(g−z), by integrating the resolvent identity. Hence the change of the unitary power at |t|≤.2 costs at most .4z/(g−z). Conjugating that unitary back by B costs at most z. Extension by zeros is an isometry in the original S norms. For errors e and f on the two separate moves the error on their product is at most e+f+ef.

Converting the resulting test error to Euclidean norm and including both moment rows gives a grid ratio uncertainty below .00009. Every quoted crossing survives these errors. These are required resolutions. The numerical readings carry no certification of the sample size needed to attain them. Trigger calibration, inferred chart errors and the conversion of the preparations to delays require separate bounds.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/cut_clock_signs.py --rer . --verify
.venv/bin/python -B -m "$m.cut_clock" | cmp - "$d/cut_clock.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_cut_clock.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/CutClock.lean")
~~~
