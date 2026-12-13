# Does a recorded opening emit a bound charged component?

**Yes, on the repeated interior of the five-count guide.** Start
with one double beside a vacancy. Record which holder receives the
charge. Keep both outcomes. Thirteen stops through count 60 require
positive spectral weight outside the frequencies of two separating
labels. No compact wave is prepared or used to obtain this bound.
On both electric settings the lower bound is **.00028 of the
whole launch**, including all translation phases. This is a lower
limit on a component. It does not say most launches stay close.

A separate terminal detector resolves two compact signals in the
same opening. They have the same negative charge and opposite
frequency curvatures. For the positive one on the first setting the
measured inverse second difference lies between **.05757 and
.05827 sweeps per squared cell**. The second setting changes that
reading by a factor above 2.9. The clocks compare reports with the
same inventory. A unique electron and its absolute energy remain open.

[Experiment](emission.py) · [Counts](emission.json) · [Independent calculation](test_emission.py) · [Collider replay](launch.mjs) · [Exact line count and curvature at rest](exchange.md) · [Commands](README.md#replay)

## What the holders record

Use the [200 holders, exterior and fields](README.md#what-changes-from-the-collision-experiment)
from Level 4, release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`,
archive SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`.
The archive supplies wiring and priorities. All subsequent tests
are simulated on fresh copies. The aperture uses indices 72 through
123. The spacing unit is one cell of two consecutive holders. Each
holder counts continuing records after release including waits.
Five matched counts form one sweep.

Put a vacancy at 4926 and a double at 4927 with incoming reading
f+3. Use f = −1 and 0 separately. After the strict write, 4926
and 4927 compare where the lower went. It carries −3 thirds. The
other holder has a neutral upper. Both outcomes occur with
probability ½, independently of the collar. Each booking keeps
its matching electrical record. Release the two labels directly
on the registered visits. There is no intervention in flight.

After five counts the lower and upper are within seven links
with probability one, even if exchange is halved. Ask instead
whether both holders have their original post-write labels.
The registered probability is below .126 and the altered value
exceeds .621 on both settings and both initial outcomes.
The independent WebAssembly replay checks all 52 original-pair
returns including count zero. The coherent terminal comparisons
below require additional instruments.

## Read the opening at a fixed point in the visit order

Write U for the native sweep and V = BA for the
[aligned sweep](../../transfer/calendar.md#match-the-clocks-then-reorder-the-visits),
even links then odd. At the terminal stop apply C = V⁻⁴ W with
the registered alignment W. Then C Uⁿ = Vⁿ C. This operation
changes the detector basis. The elapsed time stays at n sweeps.

The aligned input s = C x for either written arrangement x lives
on the original pair. To check this, form the eleven prefix layers
from the actual priorities. The first four miss both holders.
The next layer visits their two outer links. On the reachable
positions the remaining six alternate even and odd. The prefix
therefore gives (BA)³ B on this source up to an electric phase on
each sharp input. After V⁻⁴ the result is A† on the original cell
up to that phase. The [test](test_emission.py) also checks the
complex columns, including the relative phase on a coherent input.
Starting at indices 98 and 99, each label moves at most two sites
per sweep in the aligned basis. All outputs through sweep twelve
fit the aperture. No reflected amplitude enters this calculation.

For a total cell phase K, sum the output amplitudes over cells j
with factor exp(−iKj), keeping the lower's position within the
cell and the displacement of the upper relative to it. Cell zero
is 4926–4927. In this representation one sweep is V(K). The
starting vector s has norm one for every K. All comparisons
align electric writes as well as positions.

## Returns without a compact template

At each stop use these two terminal amplitudes on the same release.

1. Repeat the two entries of s across the 26 cells with the phase
   progression exp(iKj). The normalized projection has amplitude
   aₙ = ⟨s,V(K)ⁿs⟩/√26.
2. Sum over the 51 possible neutral positions for each lower
   placement, with equal weight. Compare the lower at zero cell
   phase with the low ray of the calibrated single-charge turn.
   The normalization is √(26 × 51). By the
   [uniform neutral order reduction](../../row_30/neutral_clock.md)
   the amplitude is bₙ = b₀ exp(−inρ) with the reference phase
   ρ of [the separated comparison](README.md#which-signal-do-the-holders-weigh).
   Indeed a neutral swap fixes the sum and every lower hop
   bijects the possible upper positions. The aperture contains
   the whole support, so no extra wait is needed at its edge.

For z = 1 or i use the two probabilities |aₙ ± z bₙ|²/4.
These are valid effects even when the comparison vectors overlap.
Their sum is half the sum of two projections and is at most the
identity. Score all other outcomes as misses. The two sign
differences give Zₙ = aₙ conjugate(bₙ) by the
[sign identity](Reading.lean). A common phase drops out.

Use d = (6f+9)/108. Write θ for the sweep angle after subtracting
the centre 5d/2 of the electric contribution in the aligned
convention. The observable moments are

    mₙ = exp(in(5d/2 − ρ)) Zₙ/Z₀ = mean exp(−inθ).

The mean uses the spectral probabilities of the actual opening.
K is chosen with equal chances at π ± h/√3 with h = .01. The
reference and Z₀ are identical for the two choices, so the ratio
uses their mean. The reference calibration is needed to place θ
relative to the separated continuum.

## Which frequencies require binding?

Use the [separated dispersion](README.md#is-the-frequency-available-to-separated-reports).
At K = π the four centred free angles are π ± acos(x) ± acos(y),
where the momentum of the lower is q and

    x = (1−p)cos β − p cos q,     y = (1+cos q)/2,
    t² = g²+d²/4,    g = π/4,     p = (g sin(t)/t)²,
    β = 3d/2 + 2 arg(cos t + i d sin(t)/(2t)).

Since p < ½, (x+y)/2 ≥ μ = ((1−p)cos β + p)/2 > 0.
The sum of the two arc cosines is below π, and the cosine of
their half-sum times the cosine of their half-difference equals
(x+y)/2. Hence every angle is at least 2 asin μ from zero modulo
2π. Changing K by at most h moves the upper angle by at most h
by the single crossing bound. The [interval test](test_emission.py)
gives 2 asin μ − h > 1.021 on both settings.

Therefore **the arc .80 through 1.01 is unavailable to separating
labels throughout the tested band**. At fixed K the interacting
and free walks differ only at finitely many relative separations.
Extend the forbidden coincidence positions by identity. Their
centred angle is −5d/2, outside this arc. The
[finite-rank argument](README.md#is-the-frequency-available-to-separated-reports)
therefore assigns spectrum in the arc to square-summable relative
profiles. The centre of a bound pair may travel. This inference
uses the repeated interior. On the actual finite path it proves
neither permanent localization nor a lifetime past the stops.

## A lower bound from thirteen stops

Use the integer arrays in [the reader](emission.py) to form

    P(θ) = (C₀ + Σₙ₌₁¹² [Cₙ cos(nθ) − Sₙ sin(nθ)]) / 10⁶.

The arc and coefficients were chosen by exploring the ideal
moments and optimizing a trigonometric lower bound. The
[exact check](test_emission.py) uses x = tan(θ/2). Multiply
by 10⁶(1+x²)¹² and substitute exp(−iθ) = (1−ix)²/(1+x²).
The integer numerator for 1−P has no real roots and positive
leading coefficient. That for P has negative leading coefficient
and no roots outside (17/40,69/125). This interval maps inside
(.80,1.01). The leading terms also check θ = π. Thus P is
bounded above by the indicator of the arc, point by point.
Replace cos and −sin by the real and imaginary parts of mₙ to
obtain the bound without resolving any particular line.

The average over K in [π−h,π+h] differs from the two chosen
pitches by less than .00001. Only the crossing layer depends on
K. It is a sum of three partial translations with factors 1 and
exp(±iK). The nonconstant entries describe lower transmission
between cells with the two directions on disjoint inputs and
outputs. Each derivative of positive order has norm at most one.
The product rule bounds the fourth derivative of a moment by n⁴.
The two pitches integrate cubics exactly. The fourth-order
remainders cost at most

    h⁴(1/5 + 1/9) Σₙ (|Cₙ|+|Sₙ|) n⁴ / (24 × 10⁶).

The 208 independent simulated binary banks use 2⁴⁶ attempts each.
For each frequency use ε = √(log(416/.01)/(2 × 2⁴⁶)) + 10⁻⁹
for simultaneous 99% coverage by Hoeffding, including numerical
allowance. Each complex difference has error at most 2√2 ε.
Since the true ratio has magnitude at most one, the moment error
is at most 4√2 ε divided by the measured |Z₀|. Multiply by the
absolute sum of the nonconstant coefficients and include 10⁻⁶
for the phase calibration and arithmetic.

| Field | First lower holder | Measured mean of P | Band weight at least |
| ---: | ---: | ---: | ---: |
| −1 | 4926 | .11942 | .10793 |
| −1 | 4927 | .10234 | .09041 |
| 0 | 4926 | .11989 | .10881 |
| 0 | 4927 | .07982 | .06739 |

The last column is an average over the band. The point source
gives uniform translation measure dK/(2π). Multiply the average
of the two direction bounds by h/π to get the whole-launch lower
bound at each setting. Give every untested phase zero credit.

## Two frequencies and a weighing from that same opening

Use a separate detector with the [two calibrated compact profiles](modes.py)
at K = π and π ± .004. Replace s in the **terminal** projection
by each profile, leaving the actual launch and reference untouched.
Use the same factor 1/√26 and score absent sites as zero. Each
truncated test vector has norm at most one. Record its individual
yes probability and both sign differences at sweeps 0, 1 and 12.

The [independent calculation](test_emission.py) exponentiates the
two-site generators in relative coordinates including every exit
from the profile support. At all three phases each trial vector v
obeys ‖V(K)v − exp(−iω)v‖ < 10⁻¹⁰ at the previously measured
frequency. Its weight within seven sites exceeds .98. The launch
projection |⟨v,s⟩|² exceeds .075 in each direction and is 26 times
the corresponding port probability. At rest the port is over 35
times more likely on either sharp opening than on the unrecorded
odd opening. This difference is preparation dependent.

A residual r bounds leakage in norm outside an angular half-width
a by r/(2 sin(a/2)), by spectral projection. With a = .00001
the leakage is below .000011. The triangle inequality then gives
opening weight at least (√.075 − .000011)² in each corresponding
window at the three tested K. This second check uses numerical
residuals. A point in K alone has zero measure in the full launch.
The integrated bound above uses neither template.

Read the relative frequency from −arg(Z₁/Z₀). Use it to choose
the whole turn of −arg(Z₁₂/Z₀), then divide by twelve. The
residual contributes at most 12r to a normalized amplitude,
or less than 10⁻⁹ to a port probability including the aperture
factor. Use the same ideal 10⁻⁹ per-port resolution as the
[prepared detector](README.md#predictions-that-can-fail), with
an arcsine error for each complex sign. This is an accuracy
requirement on these simulated comparisons, separate from the
binomial confidence bound. With measured frequency E(k) at
K = π+k, use the inverse second difference

    I = .004² / (E(.004) + E(−.004) − 2 E(0)).

| Field | Signal | E(0) relative to the reference | I in sweeps per squared cell |
| ---: | --- | ---: | ---: |
| −1 | First | .9155926 to .9155935 | −.05822 to −.05752 |
| −1 | Second | .9385046 to .9385055 | .05757 to .05827 |
| 0 | First | .8913953 to .8913963 | −.17785 to −.17091 |
| 0 | Second | .9588277 to .9588287 | .17471 to .18223 |

The intervals include both recorded directions. The positive
response agrees in sign with the earlier charge-passage test on
the prepared trials. The finite step here differs from its
one-milliradian current difference. These results establish
emission into a bound charged sector and resolve two contributions
under the stated calibrations. Both preserve one lower and one
upper. The common-price freedom in [Row 02](../README.md#where-the-inference-stops)
remains.
