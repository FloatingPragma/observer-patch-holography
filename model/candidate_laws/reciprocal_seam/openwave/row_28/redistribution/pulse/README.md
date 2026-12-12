# What a single transfer reveals at different delays

**Three listening loops recover their own weights and the total weight
from the spread of the signals they receive.** On the complete Level 2
sphere, 39 delay settings recover 960 corner units. With nine distant
units removed the same decoder recovers 951. It uses only nonnegative
weights on the different delays.

On Level 202 a choice of delays can make three loops agree with a whole
interval of candidate totals. **A single extra reading on a fourth loop
excludes every such fit within ten reports.** A separate
[circumference comparison](DISK.md) would turn this experiment into
a test of the physical area and Λ. The registered phase per transfer
fails that proposed calibration.

[Single-transfer calculation](read.py) · [Receipt](record.json) ·
[Independent propagation](test_pulse.py) · [Scalar proofs](Pulse.lean) ·
[Three electric loops and the magnetic cost](../README.md)

## What the listeners measure

On a fresh copy move one colour by full exchange along a seam with
three compensating spectators. Compare to parking and normalize by the
signed unit increment. The magnetic difference starts at zero. The
field propagates freely under [c2 and c3](../../../../SPEC.md).
Repeat for each possible launch seam e. Each rim reports its signed
electric sum rᵢ(j,e) to observer 0, from release through comparison
t. The markers specify the elapsed count on each reader. Use the
declared c3 pairing and a common electric scale. The recorded charge
moves, the release wiring and their preparations are specified in
the receipt. These are predicted means on commissioned follow-ups.

Define the centred flux difference from the readings,

    Fᵢ(t,e) = −[2 Σ_{j<t} rᵢ(j,e) + rᵢ(t,e)]/6,
    Dᵢⱼ(t) = 2 Σ_e Fᵢ(t,e) Fⱼ(t,e).

The flux update is Φ(t+1)−Φ(t) = −CᵀE(t)/3, so the first expression
is exactly the average of the adjacent flux differences. Mean readings
at different delays can be taken on separate copies. Both signs of
a transfer give the same products after normalization. These products
are of measured means, without the variance of single-shot instrument
noise. No unobserved magnetic variable is needed.

The replay computes all the means by reciprocity. A launch on e
and a sum on a rim give the same number as a launch on the rim and a
reading on e, since the electric propagator is a real polynomial in
the symmetric matrix K below. The receipt stores hashes, an example
transfer and the integer sums of products at every delay. A forward
calculation with each of 409 individual Level 2 inputs checks the
complete registered mean table including 26 silent inputs. The
orientation, balancing spectators and clear initial track are checked
by the [transfer instrument](../../../row_14/transfer_clock/gate.py).

## Why the delay average identifies an area

Write K = C A⁻¹ Cᵀ for the signed incidence C and positive face
weights A. The loop columns X are sums of incidence columns on
disjoint regions. Use a connected dual as in the
[one-loop proof](../../operational_endpoint/README.md). Denote their
weights by aᵢ and the total by W. Then

    J = Xᵀ K⁺ X = diag(a) − a aᵀ/W.

This follows by projecting out the single constant face potential in
the weighted coordinates. The pulses give a separate way to measure J,
without inverting the return spectrum at the receiver.

On a mode of K with eigenvalue λ > 0 set cos θ = 1−λ/18. The electric
recurrence starts with identical values at −1 and 0. Its multiplier
at j is cos((j+½)θ)/cos(θ/2). Summing at one receiver gives the
centred flux multiplier −sin((t+½)θ)/√λ, since √λ = 6 sin(θ/2).
The zero mode has no rim projection. Summation over the orthogonal
unit inputs e eliminates all cross terms between modes. Therefore
each mode contributes to D(t) exactly its term in J multiplied by

    2 sin²((t+½)θ) = 1 − cos((2t+1)θ).

The midpoint matters. Using only Φ(t) would introduce an extra
factor 1/cos²(θ/2) in the squared response. The free step on the
registered charts has 0 < θ < π on all the visible modes. These
statements use the same trial for each delay and a new copy for
each input. No assumption of independent modal populations enters.

**Finite exact version.** For each distinct visible θ choose a
positive integer m with cos(2mθ) ≤ 0, for instance the first m with
2m min(θ,π−θ) ≥ π/2. A symmetric random increment taking the values
0 and ±2m has vanishing characteristic function at θ if the combined
mass on ±2m is 1/(1−cos(2mθ)). Add these independent increments to
1 and take the absolute value. The result is a positive odd integer
2t+1. Its expected cosine vanishes at every required θ by multiplication
of characteristic functions. This is a finite convex combination of
actual delay settings that returns J exactly. It requires a calibrated
list of frequencies. Uniform averaging also tends to J by the geometric
sum but gives no fixed finite accuracy without a frequency bound.

## A fixed finite detector on the complete sphere

A range bound suffices. Put ρ = 49/50 and assume |cos θ| ≤ ρ on
the positive modes. For 39 settings use the coefficients wₜ of

    T₇₇(cos θ/ρ) / T₇₇(1/ρ) = Σ_{t=0}^{38} wₜ cos((2t+1)θ).

The recurrence for T gives nonnegative weights summing to one,
verified with integers. In general the expansion for any odd degree
is nonnegative. Expand Tₙ(αx) around α = 1. Its jth term has a
nonnegative coefficient times xʲ Tₙ⁽ʲ⁾(x) for α ≥ 1. Differentiation
preserves nonnegative cosine coefficients of these polynomials since
Tₖ′(cos θ) = k sin(kθ)/sin θ, a sum of cosines with nonnegative
coefficients. Multiplication by x does too. On the calibrated band
the residual is at most δ = 1/T₇₇(1/ρ) < 5 × 10⁻⁷. Thus

    −δJ ≤ Σ wₜ D(t) − J ≤ δJ

in quadratic form order. The [integer gap check](../../integral_area/read.py)
on both Level 2 charts establishes λ/9 > 1/25 for all positive modes.
The sum of squared differences gives λ ≤ 18 when every boundary length
in links is at most nine times its weight, checked in each case.
The gap is a supplied spectral calibration for the experiment.

Round each integrated mean F to the nearest 10⁻¹⁰. A column of values
weighted by √(2wₜ) changes in norm by at most η = 29/(2 × 10¹⁰)
since 2 × 409 < 29². The rounded norms are below three. Each entry of
the Gram matrix then has rounding error at most 6η+η², and the true
diagonal entries of J are below ten. Add 10δ to the entry error
by Cauchy–Schwarz. These error budgets apply to integrated means.

For i,j,k all different set bᵢⱼ = −Jᵢⱼ. The decoder uses

    aᵢ = Jᵢᵢ + bᵢⱼ bᵢₖ / bⱼₖ,      W = aᵢ aⱼ / bᵢⱼ.

All divisions have positive lower bounds. The interval inversion
recovers the three weights **5/6, 1 and 7** in both runs, using
the registered grid of one sixth. The total intervals are
[159.9794, 160.0212] and [158.4797, 158.5209]. Each contains just
one grid point. The changed control subtracts 3/2 from a distant
weight and preserves the three receivers and their launches. A
uniform mean with these same 39 delays misses the registered matrix
by more than 0.001 in at least one entry. The positive filter and
the [magnetic minimum](../README.md) therefore have a common measured
coefficient on this full sphere.

## Why three loops can mislead on a short record

On release 20261203-electric-seams-v1, observer 0 is 1597151118.
Use the [two-cut aperture](../../light_area/collective/README.md).
Its two manifest hashes and port digest are in the receipt. Use loops
1, 2, 5 and 9 of weights (1,1,5,2). Delays 0 through 9 require only
the surveyed columns. Every active edge in the four reciprocal
preparations has both incident columns through comparison 9.
The protocol checks launch preparations for all 2,983 inputs
with a nonzero contribution. The release contact products on the
first three rims are 14, 2 and 12 for the three opposite pairings
with the exterior. A matrix of the form J would give equal products
because each weight would occur exactly once.

Suppose the aggregation over delays is left free. On the first three
loops the seven delays 0, 1, 2, 4, 5, 6 and 7 give a nonsingular
linear system for six products and normalization. At inverse total
0 and 1/200 its solutions are strictly positive. By linearity every
inverse total between them can be imitated, including the supplied
Level 202 value. The chart has not changed. The schedule has.
These are deliberately fitted controls.

Keep the same weights when admitting one more reading, D₉₉. In the
order (11,12,15,22,25,55,99) on the named loops, take the dot product
with

    (−796, −999, 66, −128, 177, −76, 652).

This score annihilates **every** matrix x diag(a)−y aaᵀ for arbitrary
x,y. For each delay 0 through 9 the score on the records exceeds
0.37, both before and after rounding. Hence **no nonnegative normalized
combination** of these ten reports works, even allowing a common gain.
If the first six entries fit exactly, D₉₉ must exceed the prediction
by more than 37/65200. The sum of absolute coefficients is 2,894,
so independent errors up to 10⁻⁴ per product sum cannot close the gap.
The coefficients and extra loop were selected after inspecting the
response. This is an exact separation proof, without a claim of
statistical significance.

This excludes these short windows. The all-mode implication for a
complete chart continues to apply. It establishes a response to
redistributing flux. A [physical disk comparison](DISK.md) is needed
to use that response as a spatial ruler on this route.

## Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution.pulse
d=model/candidate_laws/reciprocal_seam/openwave/row_28/redistribution/pulse
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m "$m.disk" | diff - "$d/disk.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Pulse.lean" && lake env lean -j1 -DwarningAsError=true "../$d/Disk.lean")
~~~

For the two mounted Level 202 surveys pass their release observations
directory to the first command with `--mounted`.
