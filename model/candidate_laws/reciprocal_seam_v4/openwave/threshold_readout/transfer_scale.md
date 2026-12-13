# Does the exchange strength change with the measured transfer?

**The lower can be recorded in two disjoint bands of net momentum transfer.**
On the balanced path the inferred exchange width is .9950 to 1.0126
including the disturbance of the first measurement. A live electric step
can make that estimate range from .6960 to 2.9267. An interference test
shows why a changed width alone fails on the loaded path.

[Terminal frequencies](transfer_scale.json) · [Flight and detector](transfer_scale.py) · [Tests](test_transfer_scale.py) · [Local prices at the meeting](charge_detuning.md)

## Two reports of spatial phase

Keep the [200-holder experiment](connected_scale.md#one-charged-launch)
and [bridge settings](charge_detuning.md#what-the-balanced-test-misses)
u = 0, +1, −1. The two probe labels are d = .48 and 25/24. The lower has
the same initial envelope in every trial. Release `20261203-electric-seams-v1`,
Level 4, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`
supplies the contacts and their priorities. These are simulated follow-ups
with supplied preparations, isolation, phases and detector routing.

Here momentum means the phase under a shift by one two-holder cell,
modulo 2π. A port on M consecutive cells reads a Fourier index j with
pitch k = 2πj/M and retains the two positions in the cell. Use the
calibrated aligned chart at both ends. Neither the physical guide nor
its contact order is made periodic. The finite Fourier basis specifies
the analyser.

* Before inverse alignment, ask whether the lower lies in |j| ≤ 1
  on the last 60 cells, indices 80–199. The original lower envelope
  is entirely inside this aperture. Keep coherence within the yes
  result. Its frequency is .744280. Each failure scores zero in the
  later joint frequencies. A separate series omits this first test.
* The holders each count 415 continuing records from release. Remove
  any circulation and apply the original alignment. Sort the two
  marked addresses coherently into left and right registers. Store in
  a third register whether the lower is on the right (A) or left (B).
  Require the right address in the same 60-cell aperture. Use all 100
  cells for the left register. Transfer the address alternatives and
  their writes reversibly, retaining no other label record. Fourier
  analyse both registers. This is a supplied joint analyser on stopped
  copies. No intermediate position is read.
* Retain right indices of magnitude 15–18 or 22–25. Use the negative
  sign for .48 and positive for 25/24 as predicted by the
  [incoming branches](connected_scale.md#an-independently-calibrated-scale).
  Read the additional mode tests below. In outcome A the right index
  refers to the lower. Given the incoming yes record, its absolute
  pitch change lies in **[14,19] or [21,26] times π/30**. There is no
  wrapping ambiguity. These bands are bounds from a coarse first
  question. No definite initial j within its yes answer is assumed.

Sorting the outgoing order can itself change the momentum distribution.
The matched separate flights control for this selection, the aperture
and the first meter.

Only A with the first test has this two-time interpretation. B measures
the companion outcome in the same outgoing modes. The coherent tests of
A against B use other copies with the same settings. An outgoing pitch
without the incoming test cannot on its own assign a transfer to one event.

## Calibrate the two rays at each pitch

On each Fourier pair select one of two orthogonal rays. With
h = (1+i)/2 + ir use the normalized components (1,(h−1−i)/h). The two
values r solve

    r² − r cot(k/2) − 1/2 = 0.

At zero pitch take 0 and the limit at infinity. Substitution gives
the cell and sweep multipliers on the homogeneous alternating extension,

    exp(ik) = (1/2−r²−ir)/(1/2−r²+ir),
    λ = (2r²−i)/(2r²+i).

Thus |r| = |λ+1|/|exp(ik)−1| at regular pitches. A separate periodic
two-layer calculation checks every detector ray against the registered
exchange. No outcome of the collision sets these coefficients. The
right register selects r > 0. The left selects |j| ≤ 12 on 100 cells
and the root t with |t| < 1/2. For these settings the group speed of r
exceeds that of t and 0 < D = r−t < 2. On a loaded finite guide these
are detector coordinates. The live step breaks translation symmetry.

## What a single exchange width predicts

Resolve the two label orders into their sum and difference. For a
balanced active contact containing both marks the two eigenvalues are
σ = 1 and −i. Using w(h) = (h−1−i)/h and k′ = (1+i)/2 + it, the
[ordered wave calculation](connected_scale.md#an-independently-calibrated-scale)
has contact remainder and reversed coefficient

    a = (1−i)/2,    b = (1+i)/2,
    Mσ(h,k′) = σ w(k′) − (a+b w(h))(b+a w(k′)),
    Sσ = −Mσ(h,k′)/Mσ(k′,h).

This cancels the error at a meeting of the two markers. Elsewhere each
layer evolves the two rays separately. The second layer is the translated
first layer with common propagation factors in both assignments. Thus
S₁ = (iD+1)/(iD−1) and S₋ᵢ = −1. For separated waves with the faster
probe initially left, the outgoing amplitudes A and B are proportional
to S₁+S₋ᵢ and S₁−S₋ᵢ respectively. In particular

    iD A = W B,     W = 1.

This relation is for the outgoing elastic branch on the homogeneous
extension. The finite experiment tests the accuracy of that description
including apertures, propagation, bandwidth and residual overlap. A
single real width varying with pitch still requires A and B to be in
quadrature at every mode where both are present.

**Responsive control.** During the flight only, make each direct
marked-pair contact a full swap. Keep all isolated flights and the
apparatus unchanged. The difference eigenvalue becomes −1. Substituting
it for −i above gives a different signed prediction

    W* = (r²+t²)/(2rt−1).

Neither prediction uses a fitted parameter. This control changes the
exchange gate on the marked pair. It is separate from the registered law.

## Six binary frequencies per band

In the following formulas a norm squares and sums over both resolved
mode indices in the band. Unselected events contribute zero. Use separate
copies for the following questions on the two label orders.

| Frequency | Reading |
|---|---|
| right, left | ‖A‖², B₀ = ‖B‖² |
| weighted | Y/4 = ‖D A/2‖² |
| unit | U = ‖B−iD A‖²/5 |
| parallel | V = ‖B−D A‖²/5 |
| full | ‖(W* B−iD A)/√(W*²+D²)‖² |

Each row vector on the label register has norm at most one, so an
ordinary projection and calibrated random acceptance suffice. In the
last row the normalization is applied separately at each mode. The
zero of U tests the unit-width prediction directly. For a second test
let

    X = (B₀+Y−5U)/2,   Z = (B₀+Y−5V)/2.
    Apparent width = √(Y/B₀),     signed comparison = X/B₀.
    Minimum squared error = Y − (X²+Z²)/B₀.

Here X+iZ is the inner product of B with iD A. Completing the square
gives the last expression as the least possible ‖iD A−W B‖² over
**all complex constants** W in that band. It removes even a common
phase error between the order channels. With the relative phase
calibrated, Z must vanish under any pointwise real W, including one
that varies inside the band. This last test excludes only that real
proportionality of the measured modes. A detector with momentum-dependent
phase error or an additional outgoing channel can spoil it.

## What the observers compare

With the incoming test the A rates on the balanced guide are .076101
and .109338 at d = .48, and .007100 and .026542 at 25/24. As a control
send the mobile probe and the lower separately on matched guides, with
the step on the lower alone, using the same envelopes and counts.
Sort the two terminal addresses in the same way and count ties as misses.
Use a neutral upper on its own guide for the isolated probe, whose
balanced motion is identical. All 24 A readings on the registered
flights at 415 counts exceed the corresponding independent-flight
frequency by more than 280 times, including both signs of the step
and trials without the first meter.

| d | u | Apparent widths, lower then higher transfer band | Least squared errors |
|---:|---:|---:|---:|
| .48 | 0 | .99540, 1.00164 | .000016, .000010 |
| 25/24 | 0 | 1.01257, .99502 | .000015, .000016 |
| .48 | +1 | .79267, 1.31775 | .002923, .034288 |
| 25/24 | +1 | 2.92673, .85702 | .080607, .006064 |
| .48 | −1 | 1.43791, .69597 | .019854, .008596 |
| 25/24 | −1 | .83652, 1.77417 | .002805, .065017 |

The table includes the first meter. Without it the four balanced
estimates lie between .99947 and 1.00002. For those untouched launches
|Z| is below .000041 in all four balanced comparisons and exceeds .00032
in every loaded comparison. The raw order ratios could suggest a change
in strength. The two real and imaginary comparisons show a failure of
the one-width description after the step, even while the
[local exchange and electric prices](charge_detuning.md#measure-both-coefficients-at-the-encounter)
stay fixed on the original two flights.

In the full-swap control X/B₀ falls below −.18 throughout. Its predicted
full port stays below .00112 and the unit port exceeds .008. On the
balanced registered flights the full port exceeds .016 and the unit
port stays below .000004. This distinguishes a change in the gate from
an order count alone. The finite control does not make the outgoing
wave formula exact.

**Reserved stop.** After examining 415 counts, reserve count 400 on
the same launches with the first meter. Test .97–1.03 and U < .00002
in both balanced bands at both settings. Test a least squared error above
.001 for both +1 bands at 25/24. The four widths are .99706, 1.00088,
1.00908 and .99542. All four U are below .000004. The two loaded errors
are .08483 and .00435.

The [interval checks](test_transfer_scale.py) allow independent errors
of 10⁻⁷ per binary frequency and exact apparatus calibration. At 415
counts the balanced estimates stay in (.994,1.013) with the meter and
(.9994,1.0001) without it. The least errors remain below .00002 on
the balanced flights and above .0027 on loaded flights. These are
required precisions around calculated probabilities. They exclude
errors of preparation, Fourier routing, coherent write removal and
angle calibration.

**OW-23 scope.** A finite momentum-transfer reading is available on
the prepared charge. It includes the field impulse, boundaries and
the initial meter. It does not reconstruct momentum at a single
microscopic encounter. The balanced response is consistent with a
constant exchange width and the detuned one fails the simple width
test. Neither reading identifies an intrinsic electric running law or
a scale set by the lightest charged excitation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m "$m.transfer_scale" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_transfer_scale"
~~~

Omit `--mounted` for deposited inputs.
