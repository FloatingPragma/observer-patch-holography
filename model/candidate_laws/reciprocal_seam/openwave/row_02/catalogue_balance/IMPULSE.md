# Can the Level 202 charge be weighed by recoil on its two links?

**The three observers resolve a response to a pulse. The response fails a necessary test for a free particle receiving equal momentum increments.** This test keeps every energy produced by the launch, allows unresolved incident momenta and uses no value of the electron mass. The measured quantity is work on a supplied guide.

[Calculation](impulse.py) · [Predicted receiver probabilities](impulse.json) · [Exact check](test_impulse.py) · [Lean implication](Impulse.lean) · [A separate test on each line](LINES.md)

## What the observers compare

Start with the [negative single at A](README.md#what-observers-can-agree-on), observer 1553752664, and blank receivers B and C at 1553752667 and 1553752665. Preserve the original partner. This is the same geometry as [the four electric comparisons](LISTENERS.md), Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive authenticates the source and openings. All figures below are calculated probabilities on prepared copies. The guide, coherent operations, controls and exchange exposure are supplied. No service rank dates a flight.

At each link compare the exchange with holding and record how often the odd detector clicks. Add the two probabilities. On separate copies compare local occupancy, field and load before and after the pulse. Those diagonal readings are identical, so the change in the odd sum gives the entire energy increment K of this instrument. For the signed current use the quadrature that compares the first site with the second multiplied by i. Subtract half the probability of occupying either site. Sum over both links. The route fields are included in the comparisons. Measuring which link changed before recombination destroys the signal.

Use the [three-position generator](LINES.md) with both exchanges enabled. The mobile lower sees electric energies 0, ¼ and ½ on A, B and C from the observed changes and a blank opening. The ordinary comparison has no differential load cost here. The second setting adds eight times the squared load difference at each link as an apparatus control. Other exchanges and the free field step are parked.

**Preparation without a selected line.** Start sharp at A. For each of the three pairs of resolved guide energies use a fair coin to choose either zero wait or half a beat period of that pair. Average all eight records, including the zero wait. Each off-diagonal energy term then has a factor (1−1)/2. Every diagonal probability survives. This makes a stationary preparation relative to the guide with zero mean current. The three times use frequency differences of the apparatus, never the particle mass. As a control, apply the pulse directly at sharp A without preparing this mixture.

**Applied word.** A pair of turns on antipodal ports 4 and 7 gives a signed phase of π/6 on a weak single and leaves a vacancy fixed. Check the compiled two-dimensional matrices as in the [vacancy interferometer](../VACANCY_INTERFEROMETER.md). On three addressed copies of the local control use n positive pairs at A, n negative pairs at C and inverse pairs at B. Pad every site to five pairs with inverse pairs. The resulting phase at position j is q(j−1), j = 0, 1, 2, q = nπ/6. Reverse the signs on matched copies. Internal drives are restored at each completed pair. The pulse sequence, its coherent timing and the absence of intermediate field records are additional controls. The small signed turns alone are available in the compiled calibration. The pulse number sets a phase. Its interpretation as a mechanical impulse is tested below.

## A second prediction that can fail

First give the sharp rest interpretation every advantage. Suppose one increment in n denotes the same momentum change, with unknown momentum and velocity units, and the differences K are free kinetic gains from rest. The [mass-shell increment](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) requires Kₙ(2R+Kₙ) = n²s for one rest energy R and one scale s. The gains a and b at one and two pairs would fix R = (b²−4a²)/(2(4a−b)) and s = a(2R+a). No third parameter is available.

| Load cost | Candidate R | Forecast third gain | Calculated third gain |
|---|---:|---:|---:|
| 0 | 0.80066155 | 0.33102613 | 0.32258065 |
| 8 | 0.15525931 | 0.06419053 | 0.06255283 |

Both forecasts exceed the corresponding observation by 2.6181% of that observation. This is a retrospective comparison. The three-position preparation is stationary in the ensemble and need not have sharp zero momentum.

## Could a spread of momenta explain the discrepancy?

For a free positive branch, each incident momentum gives an energy of the form √(r²+(p+nd)²). Absorb the speed into p and d, and any fixed transverse momentum into r. For three successive pulses the middle value is at most the average of the outer two, by the triangle inequality. The same holds for **any fixed distribution** of incident momenta, transverse contributions and masses, provided each contribution receives equal momentum steps without changing the weights. [Lean `convex`, `packet` and `anchored`](Impulse.lean) give the point test, finite average and invariance of its sign under a common energy offset and positive calibration. Three settings are the minimum for testing the curvature of a sequence.

| Load cost | K₃ | K₄ | K₅ | K₃ + K₅ − 2K₄ |
|---|---:|---:|---:|---:|
| 0 | 0.32258065 | 0.48387097 | 0.60194368 | **−0.04321761** |
| 8 | 0.06255283 | 0.09382925 | 0.11672517 | **−0.00838049** |

The sign survives absolute errors below 0.01080 and 0.00209 per total energy respectively. For a convex increasing response to unequal forward impulses, the second step could be at most (K₅−K₄)/(K₄−K₃) = √3−1 times the first. A momentum meter resolving the two steps to better than this separation would decide that alternative. The phase steps add exactly. Twelve identical steps give the original phase, so a nonzero unbounded mechanical increment cannot be inferred merely by counting pulses.

## What produces the measured curve?

Let C be the sum of the two real nearest-neighbour coherences, read from the occupations and odd rates before the pulse. Each contributes a cosine to the odd rate and a sine to the quadrature. Thus the predictions from the initial records alone are **K = C(1−cos q)** and **current = C sin q**. The energy test gives C(√3/2−1). Reversing the pulse preserves work and reverses current. A uniform phase, a sharp launch, or a recorded position gives zero response. A positive-shell mixture and three sharp shell controls pass the respective checks.

The independent calculation projects the sharp opening onto the commuting matrices I, H and H² by preserving the three moments at A. These span the stationary algebra because A, HA and H²A are independent. This gives C exactly **10/31** or **74/1183**, respectively, and independently reproduces the two local detector probabilities on every setting. The [line comparison](LINES.md) also checks the alternative of weighing individual stationary components.

The result excludes the joint interpretation of the pulse and the work as a rigid free recoil on this guide. It leaves open a release with independently measured mechanical impulse and a separate kinetic-energy reference on the same negative single. An electron, muon, tau or another excitation with the same internal response gives the same guide readings. No 511 keV scale is inferred here.

From the RER root, after the [route replay](README.md#replay-and-verification) and [four-pair check](LISTENERS.md), run

~~~sh
study=model/candidate_laws/reciprocal_seam/openwave/row_02/catalogue_balance
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance.impulse
python3 -B -m pytest -q "$study/test_impulse.py"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$study/Impulse.lean")
~~~
