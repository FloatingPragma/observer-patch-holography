# Can a different ruler make the recoil a free flight?

**At the first stop the charge response predicts how much the
pulse changes the incident exchange energy.** Averaging opposite
quarter turns at the three crossings on the first field gives
a total increase of .62176 radians per active count above
the blank. The independent exchange comparison gives the same
reading. At the second stop
the recoil per sweep falls by over 6% for **every** fixed
nonconstant assignment of positions to the eight holders.
Unequal elapsed times also fail a separate displacement test.

[Charge reader](recoil_work.py) · [Records](recoil_work.json) ·
[Full word comparison](test_recoil_work.py) · [Scalar proofs](Reading.lean) ·
[Replay](README.md#replay)

## 2a · Which records fix the response?

Use the [stationary comparison](displacement.md) with the four
across pairs, donor 1557804867, and these eight holders in order.

    1557804864 1557804352 1557804355 1557804354
    1557806465 1557806476 1557806470 1557806471

These are simulated follow-ups on the Level 202 replica at
radius 7,904, seed 2026120202, release `20261203-electric-seams-v1`,
manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep the source correction, field, exterior and matched delay
banks. Select the least incident price in the accessible charged
sector with the donor held. Count two continuing records per
sweep at each holder, including waits. The two middle visits
are A within cells and B across the three cuts between cells.

Number sites 0 through 7 on this arm. On separate trials
choose a singleton or pair S among 1 through 7. Apply a phase
−1 when a holder in S has the lower, both at the start of the
middle interval and at its end after t = 1 or 2 sweeps. This
acts trivially on the packed arm. Retain the exchange signs at
launch and return, scoring a miss by the same fair coin as on
the blank. Divide the complex sign score by that stop's blank.
The [delay selection](displacement.md#1--why-these-readings-select-the-stated-signals)
gives, for P the charge question on S,

    z = ⟨(1−2P(t))(1−2P)⟩.

For a real position reading X define Rₜ as the slope at zero of
the mean X(t) after exp(i k X), and Vₜ as the mean square of the
operator difference X(t)−X on the unpulsed line. For X = P,

    Rₜ = −2 Im ⟨P(t)P⟩ = −Im z/2,
    Vₜ = ⟨(P(t)−P)²⟩ = (1−Re z)/2.

This measures a symmetrized two-time comparison. Reading a
sharp position in between would change the experiment. Both
quantities are quadratic forms in the positions, invariant
under a common shift. Set the first position to zero. The
seven singletons give the diagonals. Subtract the two diagonals
from each pair and halve to get the corresponding off-diagonal.
These 28 settings at each stop determine both forms.

### Predict the work at each charged crossing

Take X to be one on the right of a cell cut and zero on the
left. This phase commutes with A. Only one B visit can change
the total charge probability on its right. Stationarity gives
zero net flow through **each** link since each is used once
and is the only route across its cut. Therefore the two charge
probabilities L and R at the crossing are unchanged by B and
can be read at the ordinary stop.

Order the two alternatives with the lower at left and right.
Trace the other records after identifying the two orders by
the registered reciprocal swap. Write x+i y for the left-right
entry, retaining the probability of being at this link in the
normalization. Put Z = L−R. The difference in the two sharp
[waiting prices](displacement.md), first less second, gives
twice d for right less left at this cut. With g = π/4 set

    w² = g²+d²,    C = cos w,    S = g sin(w)/w,    D = d sin(w)/w.

The [charged visit](../../../SPEC.md#the-local-comparison) has
rows (C+iD, iS) and (iS, C−iD) up to common phase. The measured
electric difference and transfer are the same in each neutral
order. The right probability changes by S²Z−2S(Dx+Cy).
The pulse multiplies x+i y by exp(−i k). Setting the blank flow
to zero and differentiating the right probability gives

    S Z = 2(Dx+Cy),    r = R₁ = 2S(Cx−Dy).

The incident generator has transfer entry −g. The mean of
the prices after opposite pulses minus the blank is
W(1−cos k), where [elimination](Reading.lean) gives

    W = 2g x = g(Cr/S + DS Z)/(1−S²).

All electric prices are included. They cancel in this difference.
For the [bridge work convention](../../../SPEC.md) multiply by
six. For a common cell pitch the three contributions add because
the B contacts are disjoint.

For an independent reading at the sweep boundary ask for the
odd swap sign **with the lower on that contact**. On a hit score
zero, retaining the trial. On its coherent complement continue
the sign comparison. This supplied question never fires on the
packed order. One minus the normalized score at zero sweeps
gives the joint odd probability q. The independent estimate is
g(L+R−2q). It applies before B too, since the incident generator
is conserved on the visit and the sharp electric mean on this
contact is unchanged by zero flow.

| Field | Three crossing slopes | Three predicted and measured W |
|---:|:---|:---|
| −1 | .10626, .18598, .10352 | .16763, .29221, .16192 |
| 0 | .10865, .18475, .10043 | .17288, .29090, .15577 |

Fields −2 and −3 reverse the respective triples. The full
630-word calculation also applies both signs of .4 and 1.3
radians **before B**, evaluating the field and all exchange
means directly. Halving the exchange rate on the same routing
and alphabet [loses the selected beat](displacement.md) at the
original settings. The blank modulus falls below .001 and the
reader rejects it.

## 2b · Test a free velocity without choosing the spacings

| Field | Maximum R₂/(2R₁) | Maximum V₂/V₁ |
|---:|---:|---:|
| −1, −2 | .934598 | 2.179761 |
| 0, −3 | .936802 | 2.176465 |

The maxima are generalized eigenvalues. The exclusion uses
weaker inequalities tested directly on all seven directions.
The matrices R₁, V₁, .94R₁−R₂/2 and 2.2V₁−V₂ are positive
definite. Thus every nonconstant assignment gives positive
first recoil and less than .94 of that response per sweep at
the second stop. Free drift after a kick with equal elapsed
intervals would require equality of the two slopes per sweep.

Allow different **positive** elapsed times a and b. Test the
hypothesis that the two unpulsed displacements act on this
line as a and b times the same velocity, with the same ruler
and no change in velocity. This permits a spread of velocities.
Stationarity gives V₁ on each interval separately. Writing v
for the mean square velocity gives a²v = b²v = V₁ > 0, hence
[a = b](Reading.lean). The combined comparison would then
give V₂ = 4V₁, above the bound 2.2V₁. The inference requires
the effective description to reproduce these coherent readings.

### Resolution and domain

Allow absolute error 10⁻⁹ on each calculated binary probability.
With blank modulus above .019 the ratio error is below
3.2 × 10⁻⁷ including delay leakage. Each matrix entry has
error at most 2.4 × 10⁻⁷ after polarization. The largest
matrix error in the four tests is at most 3.2 times seven
times that, below .000006 in operator norm. Exact rational
elimination checks positive pivots after subtracting .00001
from each diagonal of the calculated matrices. Rounding the
matrix operations in double precision contributes less than
10⁻¹² here. A cut uses at most six positions of unit weight.
Its slope error is below .000009. For the measured waits
|d| < .042, S > .70 and 1−S² > .49. The multiplier of the
slope is below 1.7. The error in d is below 10⁻⁸ and the
population errors below 3.2 × 10⁻⁷. Allow .00002 on W.
The table digits are replay values. A sampled implementation
needs its own phase and counting errors.

The work concerns the active contact. Switching the matching
can change the price. Forces from the ends, the neutral material
or the controller are allowed by the readings. Neither the
existence of electrons at any epoch nor the equality of physical
masses across sphere levels follows from this comparison.
The [three-level check](round_trip.md#2a--which-ratio-can-we-compare-between-spheres)
compares local price ratios. It supplies no map from the first
home record of observer 0 to a cosmic age.
