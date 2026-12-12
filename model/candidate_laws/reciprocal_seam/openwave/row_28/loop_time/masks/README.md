# Can a fractional aperture evade the corner grid?

**Yes, if the observer compares an additional reading.** A right-loop
source triggered half the time and a steady half-amplitude source
give identical mean traces. The first source adds **81** to the launch
variance and **16/225** to the variance of the first return at the
other detector. A calibrated variance comparison restores the
fractional area formula exactly. These are predictions from Level 202
electric means on the declared ground preparation. The trigger and
the steady fractional field are commissioned controls. No variance
shots or physical waist measurements are claimed.

[Input means](../../quantum_words/readings.json) · [Predictions](record.json) ·
[Checks](check.py) · [Lean algebra](Masks.lean) · [Tests](test_masks.py)

## What one scalar loop measures

For a fractional mask 0 ≤ uᵢ ≤ 1 with positive face weights Aᵢ let
W = ΣAᵢ, p = ΣAᵢuᵢ and Q = ΣAᵢuᵢ². The [electric return](../../operational_endpoint/README.md)
is J = Q − p²/W. Consequently

    p(1−p/W) − J = ΣAᵢuᵢ(1−uᵢ).

All summands are nonnegative. Exact equality requires every mask
value to be zero or one, so the [corner restriction](../README.md)
remains for this identification. Adding a constant to every uᵢ
leaves the launch Cu and every electric return unchanged. A specified
dark region or an independent preparation record fixes this ambiguity.

Another definition gives the participation area p²/Q for Q positive.
It is bounded by the weight of the support by Cauchy–Schwarz, with
equality for constant illumination there. It does not generally add
on disjoint pieces. For pieces with moments (p,Q) and (q,R),

    p²/Q + q²/R − (p+q)²/(Q+R) = (pR−qQ)²/[QR(Q+R)].

Two unit loops weighted 1/2 and 1 give 2 separately and 9/5 jointly.
Requiring equality on every pair of illuminated faces again forces
one common positive amplitude, hence a whole-support area.

There is a legitimate finite meaning for the earlier spectral lower
bounds. With x = Cu, K = CA⁻¹Cᵀ and z ranging over linear combinations
of x,Kx,…,Kⁿ⁻¹x, the mask u−A⁻¹Cᵀz has the same p and squared norm
Q−2xᵀz+zᵀKz. Minimizing this norm maximizes participation area at
fixed nonzero p. This is exactly the earlier moment optimization
after rescaling z for K/9. The first eight scalar returns give
87.5274 and 91.8995 face units for the right and joint positive
launches respectively. This optimization allows signed profiles.
It supplies an effective area for a chosen sequence of responses.

## Two ways to supply the missing comparison

* **A separate reference.** Let v mark a known unilluminated patch
  of weight a. Polarization gives W[J(u−v)−J(u+v)] = 4ap, an additive
  reading for arbitrary fractional u. This uses the complete inverse
  response and independent disjointness. The short Level 202 trace
  cannot resolve the inverse response to that precision.
* **A second moment.** Select a face with probabilities Aᵢ/W. Given
  face i let a binary outcome have probability uᵢ. Its variance is
  p/W·(1−p/W). The variance of the conditional mean is J/W. The
  remaining conditional variance is (p−Q)/W. Thus the extra term
  can be read by comparing outcomes at fixed face. In a multi-face
  measurement one needs the individual conditional variances or a
  calibrated equivalent. Shared trigger correlations in a total
  signal need separate treatment.

For the second method use the [two charged circuits](../../quantum_words/README.md).
Observer 0 (1597151118) reads the right sum and observer 1597151106
the left. On fresh preparations the right writer at 1597151114 parks
or winds once. Each fixed electric quadrature has the same variance
on the ground and on a coherent displacement at a fixed appointment.
For trigger probability u and calibrated mean separation Δ, the
mixture adds u(1−u)Δ² over the parked variance. A steady coherent
displacement by u times the full field leaves that variance unchanged.
A single outcome cannot give a variance. Single-quantum counting
would require its own calibrated distribution and cannot assume a
binary click per coherent launch.

At launch Δ = 18 on the right and zero on the left. One comparison
later reciprocity gives the left shift from the signed pair returns,
3(719/270−911/270)/4 = −8/15. The replay checks both individual
detectors, both signs and the parked copy through nine appointments.
The two-cut release hashes and inputs are bound in the receipt and
replay. The unit right mask with u = 1/7 gives p/W = 1/(7W), off the
corner grid even under arbitrary halvings. Dividing the excess
variance by Δ² gives 6/49, exactly its missing term. This requires
a supplied duty and fresh matched preparations.

## A genuine single-quantum control

On the complete Level 2 chart, take the one-excitation space of the
positive modes of A⁻¹ᐟ²CᵀCA⁻¹ᐟ². In weighted face coordinates it
is perpendicular to hᵢ = √(Aᵢ/W). With P = I−hhᵀ, the face effects
P|i⟩⟨i|P sum to the identity on this space. Assume the ability to
prepare a normalized wave packet in these mode coordinates and to
measure those effects at a specified appointment. The [exact control](one.py)
checks two preparations on the 94 recorded faces, total weight 160.

* Assign amplitudes +hᵢ to faces 0 through 38 except 20 and 36,
  and −hᵢ to all others. The two sides each contain 480 corners, so
  the packet is transverse. Face i clicks with probability Aᵢ/W.
  Accepting face 1 with probability 1/7 gives a binary event of
  probability 1/1120. The variance from repeated single-quantum trials
  is 1119/1254400. The coefficient 1/7 is supplied.
* Prepare P|1⟩ normalized. Face 1 clicks with probability 159/160,
  exactly the independently recovered loop response for that unit
  face. Face 3, also of unit weight, clicks with probability 1/25440
  **without any fractional acceptance setting**. This lies off the
  corner grid even with arbitrary halvings. It is a probability of the
  preparation. The two equal areas have very different responses.

These are Born predictions on the declared transverse modes. The
actual charged winding produces a coherent displacement. Its mode
amplitudes include the [frequency-dependent kick factor](../../quantum_words/README.md#a-single-unknown-field-copy).
Selecting one excitation from that displacement alone does not supply
either packet or the face detector.

**What remains.** The probability is a detector setting in these
controls. Choosing it as a function of duration can encode any desired
curve. A physical test needs the same independently identified
[clocked diamond and widest proper area](../../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L242-L259),
with a mechanism fixing the masks from the observer records before
the clock comparison.

From the RER root run

```sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/loop_time/masks
python3 -B "$d/check.py" | diff - "$d/record.json"
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.loop_time.masks.one
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_28.loop_time.masks.test_masks
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Masks.lean")
```
