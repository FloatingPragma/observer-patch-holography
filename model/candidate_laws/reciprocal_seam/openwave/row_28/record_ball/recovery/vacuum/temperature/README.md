# Can observer 0 read a temperature from one home pulse?

**One launch and two further readings exclude an autonomous thermal
clock on the tested seam.** Observer 0 reads electric changes of
6, 4/3 and −1723/405. Any rotation of the proposed oscillator that
matches the first two values requires the last to be 6 or −118/27.
Even allowing arbitrary elapsed times and winding counts leaves
these two choices. The difference comes from responses that spread
outside the measured pair of field variables.

There is a sharper test given the declared c5 vacuum. Already the
first rotation would have to increase the squared radius on its
stationary ellipse by more than 0.005. An undriven thermal oscillator
cannot do that. The experiment rules out this particular temperature
assignment. It gives no physical temperature or value of Λ.

[Design](DESIGN.md) · [Exact readings](record.json) · [Replay](read.py) ·
[Controls](test_read.py) · [Scalar proof](Phase.lean)

## Which clock and which field?

The [earlier thermal threshold](../../../../clock_transfer/README.md)
tests the full field spectrum. Its positive-frequency ground lacks
the reverse weight of finite temperature. A local restriction can
nevertheless have a finite thermal spectrum. The
[work test](../../../../local_equilibrium/README.md) compares two
directions of displacement. Here we ask if **one** local displacement
of the restricted reference turns at a thermal phase on observer 0's
own readings.

Use observer 0 at 1597151118 and the [colour hand](../README.md)
at 1597151113. Their seam lies between the two unit faces 1 and 2
in the [Level 202 port survey](../../../../quantum_words/ports.json).
Both owners read the same change with opposite signs. The released
shot supplies a double of charge −3 at 0 and a single of charge 0
at the hand, in units of one charge third.

On each rim exchange those endpoints directly. Undo the transposition
by the complementary five-link path, walking its edges forward and
then the first four in reverse. The [full exchange](../../../../../../electric.py)
writes the charge change on each seam. Interior labels return to
their owners, so current conservation fixes every rim change from
the first swap. On each rim observer 0 gets +3 on the shared edge.
Park the field during both words. Reversing both words inverts the
launch and immediate reversal gives zero. Every initial label is
restored, whatever the intermediate stocks. The [receipt](record.json)
lists both ten-exchange words.

Use matched preparations with this displacement or idle. No later
matter current is applied. The free step and the observer's next two
appointments are the [c2 and c3 declarations](../../../../../../SPEC.md#declared-construction).
Take signed means relative to idle, using fresh copies at each stop.
These are follow-up calculations. The release records the contact
geometry and the sharp matter comparison. It contains no three-sample
vacuum trace. The thermal test additionally uses c4 and c5 in a
fixed charge sector, with unchanged transverse vacuum fluctuations
and zero initial magnetic displacement. Sharp archived electric
changes supply the current rule and the preparation labels. They
do not establish those vacuum assumptions.

## What could fix the dimensional scale?

For one canonical Gaussian pair with zero symmetric cross covariance
let Q and P be its variances in action units and ν = √(QP). The
[oscillator spectrum](../../../../cap_modular_clock/README.md#what-the-modular-clock-measures)
gives gap ε = log((2ν+1)/(2ν−1)) for ν > 1/2. For a genuine equilibrium
oscillator of angular frequency ω on the proper clock, the ratio of
neighbouring occupations gives ε = βω. Use ℏ = k_B = 1. If a measured
phase θ = ωT is accumulated during T proper seconds, then β/T = ε/θ.

On the regular [de Sitter invariant thermal branch](https://arxiv.org/abs/2005.13952)
at a geodesic centre, β = 2πR/c. On that branch, with an independently
identified proper interval and phase branch,

    Λ = 12π² θ² / (c T ε)².

This route would avoid a shell-area calibration. It requires a physical
identification of that thermal observer and of the oscillator's flow.
A local pair embedded in a larger thermal system need not itself turn
as one autonomous oscillator. A thermal reference placed by hand would
supply its own answer.

## The two allowed final readings

Divide the measured changes by the signed opening. Call the normalized
values 1, x and y. With C the oriented seam-by-face incidence, A the
diagonal face weights and h = 1/3, use coordinates q,p for the
displacements in electric field C A⁻¹ᐟ² q and raw flux A¹ᐟ² p.
The step is

    M = A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ²,      p′ = p − h M q,      q′ = q + h p′.

For d = (e₁−e₂)/√2 the seam reads the d component of q up to a
constant gain. The launch is along d, with p = 0. At each later
appointment with successive readings r,s, the normalized contrast
on the potential-centred variables q−hp/2 and hp/2 is therefore

    a = (s+r)/2,     b = (s−r)/2.

These start at (1,0). On a stationary blank the two quantities are
uncorrelated in the symmetric covariance since the variances at
consecutive appointments are equal. This also follows by completing
the square in the conserved c5 form. No conditioning on an additional
flux register is performed. An autonomous Gaussian modular rotation
must preserve the squared radius a² + g b² with some g > 0. Give it
**any** such g, even before testing the vacuum spectrum.

The first turn requires g = (3+x)/(1−x). At the second turn the
[identity](Phase.lean) is

    1 − a² − g b² = (1−y)(y−x²−x+1)/(1−x).

Thus y must be 1 or x²+x−1. Let μ = dᵀ M d and V = dᵀ M² d − μ².
The two local updates give

    x = 1 − μ/9,     y = 1 − μ/3 + (μ²+V)/81,
    y − (x²+x−1) = V/81.

All seams used by the two winds have both incidences in the survey.
The [seven nonzero contacts](record.json) of Cᵀ C(e₁−e₂) and their
face weights fix μ = 7 and V = 47/30 independently of the unknown
exterior. The direct staggered update agrees. At x = 2/9 the two
options are 1 and −59/81. The actual y = −1723/2430 leaves a squared
radius deficit 195191/4592700 > 0.0425. Absolute errors up to 1/200
in each normalized reading still exclude both values. Errors of
1/125 permit a match. This is a sensitivity check on model predictions.

For *any* nonzero spatial contrast orthogonal to the uniform mode
released along itself, the same argument applies. Since 0 < k ≤ 9
on the [positive spectrum](../../../../../../../../../Lean/Screen/AreaWeightedFaceStep.lean),
1 − k/3 + k²/81 < 1, hence y < 1. A positive spread V excludes a
single oscillator. If V = 0 the contrast lies in one eigenspace
and the c5 restriction is pure, excluding finite-temperature
equilibrium on that oscillator. This statement concerns the indicated
contrast and its canonical partner, with fixed gains and zero initial
magnetic shift.

## One reading with the actual c5 covariance

Average over k with spectral weights of d. Put

    Ω(k) = √(k−k²/36),    z(k) = √(k/(1−k/36)),
    2Q = E(1/z),           2P = E z,          η² = P/Q.

These are the variances on q−hp/2 and p. They follow from the
c5 quadratic form k(q−hp/2)² + (1−k/36)p² in each mode.
The normalized squared radius after one step is

    a² + (hμ)²/η²,      a = 1−μ/18 = 11/18.

Because (hμ)² = (1−a²) z(μ)², equality to one would require
η² = z(μ)². In fact

    z(μ)² E(1/z) − E z = 36/(36−μ) E[(μ−k)/Ω(k)].

Subtract 1/Ω(μ) inside the expectation multiplying μ−k.
The negative derivative of 1/Ω is at least 2/(81√3) on this band.
Using z ≤ √12 gives z(μ)²/η² − 1 ≥ 4V/[27(36−μ)]. The first squared
radius therefore exceeds one by at least 329/65610 > 0.005.

Even the phase and spectral width taken alone would demand a short
thermal time in comparison units. For independent eigenvalues k,l
with the same weights,

    4ν² − 1 = E[(z(k)−z(l))²/(2 z(k) z(l))] ≥ V/576.

Indeed (z²)′ ≥ 1 and z ≤ √12. Thus ε < 7.295, whereas the observed
first cosine would require θ ≥ acos(11/18) > 0.91333, including every
positive winding. This would give β/T < 7.988. The
[nominal Level 202 prediction](../../../../fixed_capacity/README.md)
would then require T > 8.14 × 10⁶⁰ Planck times. The failed radius
test prevents using this conditional number as a clock calibration.

**Control.** A single mode at k = 7 heated to β/T = 3 has the same
initial and first seam readings. Its next one gives y = −59/81
exactly. The two variances and the first angle recover the supplied
3 on the principal branch. The test distinguishes leakage into other
modes even when the first electric reading alone cannot.

## Replay

Release `20261203-electric-seams-v1`, Level 202 radius-7,904 manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The reader rechecks both manifest identifiers, the port panel and
the charge comparison. Run from the research root.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum/temperature
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.temperature
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Phase.lean")
~~~
