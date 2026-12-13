# Which charge scale can a holder identify?

**Two stationary launches give identical charge probabilities at every stop, including their measured size. One launch screens both integer waves. The other has exactly zero sign-averaged line shift on both waves.** Local exchange signs distinguish the launches and recover the wave number of each of the eighteen tested modes.

[Calculation](onset_scale.py) · [Terminal records](onset_scale.json) · [Independent checks](test_onset_scale.py) · [Two wavelengths](collapse.md) · [OW-23](../row_23/README.md)

## A direct comparison on the registered release

Use the [balanced lower and colours](extent.md#a-common-preparation) on the first six or all twelve holders from 4 to 10. Use the same archived Level 1 priorities, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. A sweep is three aligned local counts from release, including waits. These are calculated follow-ups. The archive supplies wiring. Coherent launches, access to the exchange sign including its electric writes, a link ruler and the [parked reference](collapse.md#what-the-holders-compare) for spectroscopy are supplied.

On the short guide prepare a lower with amplitudes proportional to either (1,1,1,1,1,1) or (1,−1,i,−i,1,−1). Use the corresponding sharp electric writings in every alternative. The long guide phases are in the receipt. At **every** count either launch gives probability 1/N of the lower at each holder. The rms distance from the mean is √[(N²−1)/12] links for both. These are single-stop comparisons on fresh copies. Reading locations during flight would be a different experiment.

Call the normalized launches v and w. On four more copies prepare (v + zw)/√2 for z = 1, −1, i, −i. Let p(z) be the chance of the lower at holder 4 after t complete sweeps. The measured relative multiplier is

    N [p(1) − p(−1) + i(p(−i) − p(i))] / 2 = (−i)ᵗ.

The phase gap is π/2 per sweep, modulo whole turns. The step of the prepared guide fixes the unit. Neither the excitation's rest energy nor the action-to-MeV conversion is supplied by this observation.

**A held charge reading.** Now keep the same input phases on the new electric writings when the positive broad or fine integer probe is present. On the first sweep holder 4 sees .17452242 for v and .15881091 for w on six holders, half those numbers on twelve. This prediction uses only the first contact. Its detuning δ = −4χ is half the price difference between the first and second locations. The balanced local inputs have relative signs + or −. With ω² = g² + δ² the exact two-location rotation gives

    p₊,₋ = [1 ± (−2gδ) sin²(ω)/ω²] / N.

The [separate calibration](origin.md) gives g = π/4 and χ = 1/108. No later contact in the sweep reaches holder 4. At sweep three on six holders the broad probe instead gives .295198 and .121600, the fine probe .171400 and .113693. This test follows the original fixed launch after the switch. Spectral shifts below compare stationary lines on separate settings.

## Why the two uniform charge readings are possible

Take any registered tree with a single lower among identical colours, equal electric prices for every location and one visit per edge in each sweep. Suppose a pure sweep mode has equal charge-location probabilities after every count. At an active pair write the two incoming amplitudes as a,b. The gate multiplies their sum by one and their difference by −i, up to the common price. Equal output magnitudes require Im(conjugate(a)b) = 0. Equal input magnitudes therefore give b = ±a. Only an odd contact multiplies the two amplitudes by −i.

Each vertex must accumulate the same number of odd contacts modulo four for a sweep mode. Degrees are at most three. A leaf then forces this common number to be zero or one. Zero gives v. One requires a perfect matching. Two distinct perfect matchings would form an alternating cycle, impossible on a tree. For a given matching prescribe opposite amplitudes at matched visits and equal amplitudes at all others. Undoing the known earlier factors of −i translates each prescription into a fixed ratio of the two initial amplitudes. The tree allows all ratios simultaneously and fixes them up to normalization and common phase. The resulting w has precisely the reported multiplier. This classification concerns pure stationary modes with uniform readings at every count.

## A sign calibration of wave number

For each contact stop a fresh copy just before its assigned comparison. Let B sum the local odd exchange probabilities over one sweep, including the electric interchange. The two launches give B = 0 and 1. In w the N/2 matched contacts each contribute 2/N. For arbitrary stationary modes on the balanced **path**, the following conversion holds on the branch g in (0,π/2),

    cos k = (1−B) / √[cos²g + (1−B)² sin²g].

Indeed the [free path dispersion](../consensus/RECOIL.md#why-the-frequencies-have-this-form) is θ = 2g − 2 arcsin(sin g cos k). The equal-price charged path has the same exchange matrices after removing its common phase. Differentiate the simple eigenphase with respect to g. In the product of visits each derivative inserts the exchange generator I−S at that contact. Its expectation is twice the measured odd probability, giving

    B = (dθ/dg)/2 = 1 − cos(g) cos(k) / √[1 − sin²(g) cos²(k)].

Inverting gives the displayed formula without tuning the physical gate. The receipt supplies stationary inputs computationally and uses only pre-visit sign probabilities and g for the conversion. The [independent neutral ruler](extent.md#results-with-a-separate-ruler) verifies 1−cos k on every mode of both lengths within 10⁻¹² in ideal probability arithmetic. Here v has k = 0 and w has k = π/2. The inferred k is a standing-wave label in inverse links. A conserved continuum momentum would require a separate correspondence.

## An exact cancellation and a control

Use the [recorded endpoint return probabilities and decoder](collapse.md) to track the ordered lines from zero probe. For each integer probe u take θ(0) − [θ(+u)+θ(−u)]/2. The new control has the same squared norm as either wave. Extend each short profile to twelve holders by inserting a zero and then its reversed negative. All extra integers use the same exterior return paths.

| Short profile | Shift of v on six and twelve | Shift of w on six and twelve |
|---|---:|---:|
| 1,1,0,−1,−1 | .03453061 | 0 |
| 1,−1,0,1,−1 | .00440247 | 0 |
| 1,1,−1,0,−1 | .02232667 | −.00710341 |

The [order and reflection proof](collapse.md#which-effects-cancel-exactly) reduces the twelve-holder comparison to six. For the two undistorted waves the six-site prices also mirror. Schedule the two halves together in mirrored order with the central edge alone last. At zero probe the π/2 line is odd under reflection in this schedule. It remains on that branch by simplicity. Folding onto the left three sites gives one visit on each edge and a price 2g at site 2 during the joining visit. The equal-price odd mode of the six-site guide fixes this branch before the sign change.

To verify the cancellation, write d for the three location prices relative to parking, c = exp(−2ig), and

    a(δ) = exp(−ig+iδ)[cos ω − iδ sin(ω)/ω],   ω² = g² + δ².
    A = a((d₀−d₁)/2),    B = a((d₁−d₂)/2).

The local factor a removes the first site's own diagonal phase. The other site's factor is c times its conjugate. Multiplying the three visits gives the trace T and determinant D of the folded unitary,

    T = exp(−3id₀)A + c exp(−3id₁) conjugate(A) B + c² exp(−3id₂) conjugate(B),
    D = c³ exp(−3i Σ d).

For the broad wave d = (0,x,2x), x = ±8χ. Then A = B. Divide the unitary by c exp(−3ix). It has determinant one and real trace. Its cubic has a root at one, so the tracked angle is 2g + 3x. For the fine wave d = (0,x,0), B = c conjugate(A). Reversing the probe gives T(−x) = c² conjugate(T(x)) and D(−x) = c⁶ conjugate(D(x)). Trace and determinant specify the unitary cubic. Its roots therefore conjugate and rotate by c². The simple middle line starts at c and pairs with itself, giving the same cancellation. The range and absence of crossings follow from the short-guide phase bound in the linked proof. The distorted control breaks the second reflection, lifting this cancellation.

**Consequence for OW-23.** The first response to a changed probe, the stationary response and the measured radius answer different questions. All comparisons recover χ = 1/108 by the complete-line sum. Source wave number helps distinguish equal charge profiles but the supplied wave number and the guide's first gap do not identify a lightest charged excitation or predict an intrinsic coupling onset. The [matching and threshold inputs](../../../../../Lean/Screen/RGRepresentationFrontier.lean) remain open on this law.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.onset_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_onset_scale"
~~~
