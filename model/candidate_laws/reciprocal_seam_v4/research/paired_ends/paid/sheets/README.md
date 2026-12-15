# Weighing from two sheets

**2a · Each receiver recovers the separation and the same
rest price from boundary measurements.** L adds a lower
and R removes one on separate copies. They use two moving
work lines each. Neither the work at rest nor a normal
momentum selector enters the fit.

[Design](PLAN.md) · [Detector](bench.py) · [Inference](reader.py) ·
[Delay reconstruction](echo.py) · [Charge and motion](delivery.py) ·
[Independent matrices](test_sheets.py) · [Scalar implications in Lean](Reading.lean)

The [Level 202 dimension test](INERTIAL.md) uses the archived
histories separately. Even with different constant velocities
and clock rates, four receiver histories and one more home
event need three spatial dimensions for an exact flat chart.
Removing any one of these five inputs admits a planar fit.
The history leaves the physical volume undetermined.

The [standing charge](current/README.md) independently recovers
the four geometric integers before either receiver reads the
colour survey or the amount paid. The transverse currents
distinguish two charges with identical work spectra.

Two other measurements use different inputs. The
[winding experiment](winding/README.md) weighs the whole
spectrum without a line selector and resolves two low
responses at the same price. In the [plane experiment](turns/README.md)
the banks recover that price using pulses on the charged
links. Reversing the plane order reverses the signed tap
on the same trials that measure charge and exchange.

The [neutral visitor](electric/README.md) weighs a moving
charge from energy returned to a square on the other sheet.
The [v4 end receivers](electric/CUT.md) reject independent
motion at four counts on the registered two-charge path.

The [point measurement](points/README.md) uses local supply
and pairs of addresses in place of a momentum selector. The
spectral weights and a [separate pulse calibration](points/CLOCK.md)
at 1950 give two measurements of the normal period.

The [short work comparisons](moments/README.md) recover
the individual links before any line is resolved. One hidden
component carries over 99.5% of the unseen link variance in
the independent cosine family. A [single matching](moments/MATCHING.md)
from a sharp v4 launch fails the local distribution test.

## What is measured?

Use the [filled guide](../packet/WORK.md) with eight
internal pairs and a colour signal on each of three
periodic paths through each address. These signals
use the [two matchings](../TRAVEL.md) of equal-charge
colours. The construction extends the [v4 booking](../../../../SPEC.md).
Its cycles, twist, charged hops, switches and occupied
reference are supplied. These are synthetic comparisons.

L and R each count T = 256 continuing records including
waits from their matched release. The clocks have equal
rates by construction. A time on either clock refers to
a local event after its release. Sheet selectors cover
both periodic surface labels. The phase cut, interference
of two sheets and clock matching require coherent apparatus.

| From local counts and a two-sheet comparison | L | R |
| --- | ---: | ---: |
| Period and lateral shift on return | 124, (51, −34) | 124, (51, −34) |
| Separation along the oriented normal | 47 | 47 |
| Normal distance in neutral group-delay counts | 132.9357 to 132.9364 | 132.9357 to 132.9364 |
| Symmetric price, radians per T | .29356 to .29574 | .29399 to .29525 |
| Signed stock fee, same units | .08909 to .09077 | −.09054 to −.08955 |
| Predicted local debit at rest | .38418 to .38499 | .20434 to .20482 |
| Reserved observation at rest | .38450 to .38460 | .20451 to .20459 |

The clocks, phase scale and period give a local comparison
in the declared array. The distance is inferred from the
long-wave speed and the recovered number of translations.
First signals can precede this delay. A proper range
requires the hypotheses of the [ten-distance curvature test](../../../../openwave/row_26/tetra_ranges.md).

## Can the receivers infer the third coordinate?

Let q = π/(4T). On a sheet use pitches aq and bq. At the
cut apply phase c/2. With period D and shift (i,j), the
allowed normal pitches p satisfy

    Dp = 2πl + A,     A = c/2 + q(ai+bj).

This is the Fourier form of a return at the shifted sheet
address. The same cut acts on both probes. The neutral
mark is launched at one sheet, with its two input seats
sampled equally. Compare against the idle arm with its
known phase removed. In the two-seat block write x for
half the relative sweep angle multiplied by T. The trace
of the two matchings gives

    x = T arcsin(2v sin((p−π)/2)),     v = 1/(2√2).

Use the [surface comparison](../TRAVEL.md) at q on each
sheet axis for v. For the normal return take the sum of
sixteen independent centred uniform sweep delays of
length T. The resulting integer has either sign. Reversing
the sign of a lag conjugates a return. Averaging over the
delays multiplies a line by

    F(x) = [sin x / (T sin(x/T))]¹⁶,     F(0) = 1.

The two local contrasts are the averages over the D
pitches of F and F cos(2x). The second uses equal shifts
by ±T sweeps. For the comparison between sheets use the
cosine or sine fringe at separation h. Equal mixtures of
the plus and minus superpositions weighted by their signs
give the additional factor cos(ph) or sin(ph).

For even D only p = π+A/D contributes above the
[error allowance](#resolution). At 000 the first contrast
gives 1/D. Its cosine fringe gives (−1)ʰ/D. At 001 take
half the arccosine of the local ratio and use A = .5 to
check the speed. The sine fringe divided by the local
contrast and parity gives sin(.5h/D). This is injective
for 0 < h < D. At 101 and 011 the unknown A is positive
for either permitted shift. Invert x to read the two
integers separately. Require one admissible integer in
each interval. The ratio error for a/b with component
errors ε and b > ε is ε(1+|a/b|)/(b−ε).

### How much information must a plane carry?

A separate test uses word 001. L records the complex
one-mark return C at sweep lags 0 to 29999. R records
the corresponding amplitude B at 320 fixed times tᵢ,
all at least 128. The matched seats can be represented
by a coherent copy label, so that C(t) = ⟨L|Uᵗ|L⟩ and
B(t) = ⟨R|Uᵗ|L⟩ for the same unitary. Interfere each
arm with its own coherent reference. No interior
reading enters the reconstruction.

Form Gᵢⱼ = C(tⱼ−tᵢ) with diagonal one. Use the conjugate
at negative lag. For complex entry error η = √2 ε the
operator error is at most 320η. There are **248**
eigenvalues above that threshold. The smallest resolved
one exceeds .0169 against an error below .000082.
A stationary linear unitary realization needs at least
248 distinct eigenphases visible at L, since each phase
contributes a matrix of rank at most one. Two seats
per layer require at least 124 layers in this mode.
The two-matchings block attains the bound.

For an unsampled remote delay s, form bᵢ = C(s−tᵢ).
Solve Ga = b on the resolved eigenvectors. Predict B(s)
as Σ aᵢ B(tᵢ). For any coefficients chosen from these
records, the squared norm of the target column less the
combination of delayed columns is at most

    1 − 2 Re(a†b) + a†Ga + η(2‖a‖₁ + ‖a‖₁²).

Use the measured G and b. Take a square root and add
η(1+‖a‖₁) for the comparison with R. This argument
requires no bound on neglected dimensions. It predicts
all eight reserved amplitudes, including both quadratures,
within .015 without a speed or period. The largest
observed discrepancy is below .0000004. Using the fitted
period and separation instead predicts each quadrature
within .00000006. At 68 sweeps R measures about −.17562.
An offset of one normal cell fails the geometric forecast.

An explicit alternative assigns each planar address D
internal pairs. Route the second matching from pair j
to the next internal pair, with the shifted surface wire
and the phase on wrap. Store each charged cell beside the
corresponding pair. Relabelling the normal coordinate
as that index intertwines every operation, including the
charged generator and the two sheet taps. This planar
description ties every reading. The lower bound concerns
linear memory in the selected mode. A preference for three
extended directions needs a restriction on local resources
or a physical comparison that distinguishes constructions.

## Which charge travels on that geometry?

Use the [packet profile and filled reference](../packet/WORK.md).
A zero-price supply seat on the injecting sheet starts
filled at L or empty at R. Rotate by π/2 between that
seat and the selected sheet mode. The energy-preserving
lift translates the store opposite to the bank change
on every matrix element. Use the same signed fee for
every added lower and reverse it for a removal.
The [cosine-squared meter](../packet/POINTER.md) has
half width 10⁻⁵ radians per T. Source assembly,
preparation of its compensating exterior and reset are
outside the switch balance.

At each normal pitch let J reverse the eight internal
seats, S shift down and k = (aq,bq,p). Diagonalize

    d = 1 + Σ(1−cos kᵢ)²/2,
    M = (Tπ/16)(dI−2S)J,     yᵢ = Tv sin kᵢ.

In each eigenvector of M with eigenvalue m the two
parities have generator mτ_z + τ_x σ·y and energy
magnitude e = √(m²+|y|²). The input contains every
normal pitch with equal weight. Its internal squared
projection on the eigenvector, divided by D, gives w.
For sign s = +1 at L and −1 at R take parity s. The
fraction available for transfer is f = (1+m/e)/2 on
either sign. The joint measure on delivered lines is
w f at debit e+sμ. This follows by projecting on the
empty positive band or the occupied negative band.
The full calculation includes both signs of m.

Write A = Σwf and B = 1−A. An undelivered rotation acts
on the sea by the occupied or empty projector of the
selected seat. The original component has amplitude B.
Its orthogonal component is a particle and a vacancy
with squared norm AB. Thus the delivered, unchanged and
disturbed probabilities are A, B² and AB. The disturbance
costs BΣwfe + AΣw(1−f)e per attempt. It cancels the fee
and exceeds 37.94 radians per T in each ordinary setting.
The bank measures each contribution and the total on
fresh copies by comparison to a uniform threshold in
[0,512]. At most two energies below 256 enter. The
largest ordinary balance residual is below .000063
against a simultaneous allowance of .00028.

### The two moving debits

Read F times the cosine and sine of the store loss
on signed transfers. Give the other outcomes zero
signed mean. The complex phase gives the lowest
debit within the [resolution](#resolution). Its
squared kinetic term is Y = |y|² at p = α/D,
where α is the cut phase including the lateral
shift. Write x for the positive price at zero.
Apart from the bounded change of the internal link,
W = √(x²+Y)+sμ. At words 100 and 111, take the
difference Δ = W₂−W₁ and use

    e₁ = ((Y₂−Y₁)/Δ − Δ)/2,     x² = e₁² − Y₁,
    sμ = W₁ − e₁.

Require positive resolved Δ and x². Widen each
input before inversion. Predict a further debit by
adding √(x²+Y)−√(x²+Y₁) to W₁. The difference is
monotone in x and v, with opposite signs for the
two derivatives. Use opposite interval endpoints.

On the reserved words compare three further readings.

* Inject on the left internal port with either
  eigenvector of each spin axis j. The fractions are
  (1 ± s yⱼ/e)/2. Multiply their difference by s and
  divide by their sum. The cosine work factor cancels.
  The three words 00−1, 01−1 and 1−1−1 give a smallest
  singular value above .20 after the Frobenius error
  deduction. A fixed linear projection of a planar
  current into these ports fails. An internal response
  with three components can pass.
* Interfere the two injection sheets using a quarter
  turn and both signs. The sine fringe divided by the
  one-sheet cosine score gives sin(ph). This uses a
  fixed orientation of the two stock modes.
* Compare the work itself. Both banks pass five
  reserved work, fifteen spin and five fringe tests.

| Changed charge with neutral paths fixed | Missed work per bank | Missed spin | Missed fringes |
| --- | ---: | ---: | ---: |
| Ignore the shift | 5 | 9 | 3 |
| Slow normal hopping by 10% | 5 | 9 | 0 |
| Reverse the normal spin coupling | 0 | 4 | 0 |
| Use π/8 for the speed | 5 | 9 | 0 |

An inferred fee outside the stated interval independently
rejects R for the first two changes and L for the last.
The table keeps the extrapolated tests on those banks.

### Can identical clocks hide different work?

**Yes.** The [folded line comparison](../../../../openwave/row_23/price_cycle.md)
on the registered two-lower stock motivates a control on
this guide. Add 2π times the sign of the free generator
per single count, keeping the charge fee fixed. This
spectral change need not be local. All integer-count
propagators and spectral projectors agree. Each added
particle or vacancy costs an extra 2πT in work units.
The periodic scores F(u) and F(u) exp(iu) are unchanged.
An absolute energy store need not agree. The work bound
for the ordinary switch also need not hold on this control.

On fresh copies [ask the store](store.py) whether a signed
transfer spent between zero and one radian per T. Ask
separately whether it passed that gate and its debit
exceeded an independent uniform threshold on [0,1].
Take the ratio of these joint rates. The pointer support
lies entirely inside or outside the gate on each line.
Symmetry of the pointer gives the selected mean without
a periodic frequency filter. The gate is fixed in work
units and covers the isolated line on all three ordinary
settings. Use 100 and 111 for the fit and 000 for its test.

| Bank | Rest price from the two debits | Predicted debit at rest | Direct reading |
| --- | ---: | ---: | ---: |
| L | .29434 to .29475 | .38446 to .38463 | .38453 to .38457 |
| R | .29437 to .29473 | .20447 to .20463 | .20453 to .20457 |

Over .0059 of all attempts pass in every ordinary setting.
After the spectral change each joint pass probability
is below 9.1 × 10⁻⁸ at the stated precision. This separates
the two generators using the physical assumption that the
store pays unwrapped energy. Stroboscopic readings alone
cannot establish that assumption. Neither the work unit
nor the charged generator transfers to the registered stock.

### Can one weigh without assuming the neutral speed?

A [separate comparison](independent.py) takes fresh counts
at 0−10 and 101. Use the three signed spin ratios r at
each moving setting. Their measured normalization gives

    z = 1/√(1−|r|²) = e/|m|,     W = z|m| + sμ.

Require |r| < 1 and separated z intervals. The price
is (W₂−W₁)/(z₂−z₁) up to the link correction. Widen
the numerator by 6 × 10⁻⁸ times the sum of the upper
ratios. Predict W at rest from W₁−(z₁−1)x with the same
link allowance on the first setting. This procedure uses
the two-band projection and the work clock. It receives
no colour counts, pitch registration or speed.

All five constructions recover a price compatible with
.29455 and pass their stationary check on each bank.
On the common guide L gives .29221 to .29691, R gives
.29344 to .29578. Reducing the internal coupling by a
quarter separates the price from that interval.

Only after weighing, compare e rⱼ with T sin kⱼ in the
second exposure. Both signed coefficients agree with
the colour speed on the common guide. All four changed
constructions miss the normal coefficient. Under the
slow normal term L measures .31528 to .32109. Assuming
the colour speed there instead gives an apparent price
above .38789 and fails the held work readings. A missing
shift can imitate slow motion in this coefficient.
The reserved fringes distinguish the two.

### Is it the same delivery?

A further experiment selects word 01−1. Use the measured
transfer and retain each work reading u with probability
F(u). Keep the joint rates per attempt, including misses.
L and R resolve selected fractions about .001664 and .002999.

* Compare an early injection with injection on the other
  sheet 3T counts later. Reverse direction for the vacancy.
  The vacancy conjugates the spatial phase. Both signs
  give the phase ph−3W in this comparison. The switch
  translations are identical for the same final line.
  The two complex errors per attempt are below 1.1 × 10⁻⁷
  against allowances above 1.9 × 10⁻⁶. This is a timed
  interference measurement with controlled work paths.
* Put the selected transfer through the [electric
  comparison](../packet/ARRIVAL.md) with fields ±1
  on separate copies. Divide the two signed contrasts
  by the selection rate. Multiply the difference of the
  principal arcsines by 27. The intervals in thirds are
  [−3.0070, −2.9941] and [2.9965, 3.0037]. The exposed
  test cut is absent during the work measurement.
* Carry the aperture and cut through π rotations about
  the two surface axes. For signs (a,b) on the surface
  with ab = −1, reverse the normal, change the shift to
  (−ai,−bj) and reverse the dial. Use signed addresses
  before reduction modulo the period. These are maps
  between rotated copies. A fixed shear need not be a
  symmetry of one copy. Conjugation by the corresponding
  Pauli matrix gives exactly the reflected odd hops.
  Under one common spin lift on every seat the three
  hopping matrices fix it up to phase. The [order
  comparison](../packet/ARRIVAL.md) gives a minus on the
  odd bank. Erasing order gives half that joint rate.
  This assumes coherent chart turns.
* Mix two selected copies on a balanced turn. Distinct
  work lines have disjoint meter support on this setting.
  For selected line probabilities bⱼ per attempt and
  B = Σbⱼ the joint split probability on equal inputs
  is (B²+Σbⱼ²)/2 by the occupied minors. Opposite spins
  give B²/2 since the projected parity overlap is scalar
  on spin. Both banks resolve the difference. Graded
  exchange is a design input here.

### Can the work clocks differ?

Apply the [six local marks](../../../../openwave/row_26/clock_balance.md)
to the [sheet pilot](clocks.py). This uses the interval rule
from the [two tagged returns](../../../../openwave/row_27/paired_returns.md)
on a different apparatus. Both sheet axes and the cut are
at zero phase. Two independent tags start seven sweeps
apart. L marks each contact and holds the preceding full
sweep answer on intervening counts. R marks each completed
pair. Use independent origins on the two clocks.

On each path take the first absolute trace above .1 with
the complete interval separated from threshold. The trace
is the mean of cos(nω) cos(ph) over the neutral pitches
at sweep n, with ω = 2x/T. The relay uses this mark on
a calibration ensemble and launches a fresh pilot at the
corresponding mark on matched copies. Its recorded wait
is w in R units. L measures a unit exposure through the
return detector separately. Scale the threshold by this
gain with its count error. Weakening that detector to .7
costs a count if its calibration is omitted.

| Setting | Between sends, turns, receipts | Raw half trip at L | Corrected |
| --- | --- | ---: | ---: |
| Prompt | 14, 7, 14 | 132 | 132 |
| Three R counts waiting | 14, 7, 14 | 135 | 132 |
| Return detector at .7 | 14, 7, 14 | 133 | 132 |

Require equal waits and stationary paths. For intervals
l, m, r the local count ratio is ρ = m/√(lr) = 1/2.
After gain calibration subtract w/(2ρ) from the half
trip. The result is a threshold time. It differs from
the group delay. This calculation gives no response
of propagation to a source.

Use fresh work trials at 0−10 and 101. The meter on R
resolves radians per 256 of its own ticks. Each energy
before pointer convolution is twice the value per 256
L ticks. This conversion is supplied at the meter and
withheld from the price fit. Doubling these particular
vacancy lines keeps them in the first quadrant. For
other lines folded above πT/2, the absolute sine ratio
uses distance to πT, at least πT−512. The link bound
below also covers twice the correction.

L reads .29224 to .29693 and R reads .54910 to .62513.
The intervals first overlap after converting R by ρ.
Keeping the same pulse records and changing only the
R meter to read per 256 single contacts gives .29326 to
.29560. Conversion by ρ then fails. Stable attachment
of each meter to its clock is a physical premise.
This comparison constrains relative rates only.

## Resolution

Use 2⁵⁰ independent trials per binary marginal with at
most 65536 marginals in the replay. The code samples
their binomial laws directly. The signed error is

    ε = 2√(log(2·65536/.01)/(2·2⁵⁰)) + 10⁻⁸.

Hoeffding and a union bound give simultaneous 99%
coverage for sampling. Coupling the seeds between
controls requires no independence across questions.
The last term covers spectral leakage and meter width.
Numerical comparisons use double precision with
independent matrix checks.

* |α| < .9. Every other normal pitch has distance
  at least (2π−.9)/136 from zero modulo 2π. For colour
  use distance from π. For charge within that distance
  of π, d > 2.99 and the least singular value of dI−2S
  exceeds .99. Elsewhere away from zero the sine term
  alone bounds the price, even at .9v. Higher internal
  lines near zero have singular value at least 2−d by
  deleting the first row and column of the squared link.
  The unwanted magnitudes after the fee and pointer
  shift lie between 3.08 and πT/2. For 3.08 to 4 use
  |sin u| ≤ |u−π|. From 4 to 12 bound the numerator
  by one and the denominator by u(1−u²/(6T²)). Beyond
  12 use 2u/π below the denominator. The ratio is below
  .251 throughout and its sixteenth power is below
  10⁻⁹. Total absolute spectral weight is at most one.
* The window is a characteristic function of a centred
  sum in units 2/T with variance below 16/3. Multiplying
  by exp(iu) gives second derivative bounded by 1+16/3.
  The symmetric pointer therefore perturbs a contrast
  by less than 4 × 10⁻¹⁰. The positive selected lines
  use the short phase branch. A complex contrast z
  costs asin(√2 ε/|z|) in phase. The k-dependent
  change of M is bounded by
  (Tπ/16)(2q⁴+(.9/116)⁴)/8 < 6 × 10⁻⁸.
  Include this norm in the price and spin intervals.

The inferred branch is the lowest one by the
[internal-link bounds](../../SCALE.md) and the displayed
separation. A fee per stock cancels from the moving
difference. Neither this cancellation nor the geometry
calibrates a count in seconds. The Planck-count
identification of this guide excludes the electron
scale. The shared reading establishes no physical
electron identification, native v4 spin lift or
observer preference for a unique continuum dimension.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets
OPENBLAS_NUM_THREADS=1 python -B -m "$p" --raw
OPENBLAS_NUM_THREADS=1 python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p"
~~~
