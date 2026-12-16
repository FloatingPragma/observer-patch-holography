# A short range measurement and its failure on a weighed pulse

**An interior station can measure both ranges without a clock origin at
either neighbour.** The first two nonzero replies on each of two pilots
give two and three cells. They also recover the exchange angle. A separate
echo resolves the order. The same instrument gives conflicting lengths
on a [signed pulse](mark_echo.md), even allowing each station its own
clock rate.

[Calculation](early_ruler.py) · [Readings](early_ruler.json) ·
[Checks](test_early_ruler.py) · [Joint clock test](thermal_transfer.md)

## 2a · Two pilot settings

Use the same supplied [colour guides](../row_28/guide_current.md) and
exterior as the joint clock. The associated launch group is on Level 202
r13952, release `20261203-electric-seams-v1`, seed 2026120202, manifest
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups. Four-tap groups A,B,P start at
1542,1546,1552 on each path. Holders count two continuing writes per
sweep. A cell is the pair served on the first write. Use fresh copies
for each direction, stop, launch and terminal question. Keep all trials.

On either path use each profile E=(1,1,0,0)/√2 and D=(1,1,−1,−1)/2.
At a sender tap apply the [two local kicks](mark_phase.md) exchanging
1 and 3. At a receiver tap take −ΔY+iΔX as there, counting 2 as zero.
Sum with the profile weights at both ends. On the blank this gives
exactly the amplitude of the one-colour pilot. Denote the two successive
nonzero-onset samples by e₀,e₁ and h₀,h₁ respectively, including the
sample immediately following onset even if zero. Resolve consecutive
sweeps. No absolute onset label enters the decoder. A separate nonzero
gain, phase drift of unit modulus, or unknown initial wait on each tape
cancels, provided its gain magnitude stays fixed and the complete front
is available.

For a homogeneous angle 0<κ<π/2 and cell distance d≥2 write
a=exp(−iκ)cos κ, b=i exp(−iκ)sin κ. Set

    A = |e₁/e₀|²/4,   B = |h₁/h₀|²/4,
    u = √[(A+B)/2−1/4],   c = 1/2+(A−B)/(4u),   d = 1+(u−1/2)/c.

**Proof.** In cell momentum k the even pilot resolvent has denominator
1−2z(a²+b² cos k)+z²(a²−b²)² and numerator
1+z[a−2a²+(b−2b²)cos k] by the two swaps. For distance d≥1 its Fourier
coefficient is P(z)r(z)ᵈ, where the small root satisfies
r+1/r=[1−2a²z+z²(a²−b²)²]/(b²z). This follows by equating Fourier
coefficients from d=2 onwards. Expansion at zero gives
r=b²z(1+2a²z+…) and P=1/(2b)+az+… from the coefficient at d=1.
D multiplies the transform by 1−cos k, hence this coefficient by
1−(r+1/r)/2 for d≥2. The fronts are at d and d−1 respectively and

    e₁/e₀ = 2a(b+d a),     h₁/h₀ = e₁/e₀−2(a²+b²).

Putting c=cos²κ gives A=(dc)²+c(1−c), B=(dc+1−2c)²+c(1−c).
Thus u=(d−1)c+1/2, proving the inversion. At π/4 both complex ratios
are 1−id. A changed-turn control at π/6 recovers c=.75 while keeping
d=2. This tests separation of exposure and spacing in the specified
uniform family.

## Held echo

The blank legs AB and BP give d=2,3. With neither orientation supplied,
AP is five cells or one on this line. Use the even return at A. At one
of n+1 equally likely boundaries through sweep n, book an exchange at
P's first pair with a minus sign on 3 on each site, with no free step
in the tag. As in the carrier-motion active echo, multiply the untagged
minus tagged amplitude by (n+1)/2. The half difference of identity
and negative exchange projects onto the even pilot on that pair.
Summing over appointments convolves the two directional replies. Thus
onset is 2d and the next-to-first ratio is twice the one-way ratio.
The independent replay through 11 sweeps gives onset 10 and ratio
2−10i, excluding the opposite placement (onset 2 and ratio 2−2i).
The first signal has magnitude 1/2048. The timing requires a prompt tag,
matched appointments and resolved signal. This recovers order up to
reflection and range in cells of a supplied guide.

## 2a → 2b · Keep that ruler fixed

Mix the blank with probability t of the unit signed pulse of width 1/80,
N=960. The [source reading](six_marks.md) on separate copies gives
M_N=27.62438661 and central energy M_N/2 in the prescribed units. Start
the probe at sweep 360. Pool signed replies before taking ratios.
Tracing out the other guide removes the sign coherence exactly. Reversing
the hidden sign therefore leaves every single-path reading unchanged.

The calculation propagates the unprobed colour 2 and its overlap with
a colour 3 injected only at an unblocked sender. At a common contact
use one partial swap of the two colours. The kick difference removes
all even terms, including excitation-independent backgrounds.
Both paths keep their original priority, charges and first possible
arrival times. At t=0 the derivatives of the inferred distances are

| Path | A to B | B to A | Directional mean |
|---|---:|---:|---:|
| E | −.001727919 | −.001286702 | −.001507311 |
| D | −.002650658 | −.002786018 | −.002718338 |

For stable complex calibration between live and blank,
A′=(1+d²) Re(e₁(live)/e₁(blank)−e₀(live)/e₀(blank))/2,
and likewise B′. Then d′=B′+(2−d)A′/d. These are continuous diagnostic
outputs even when no integer distance fits.

**One path suffices.** On D sum forward minus reverse slopes around
AB,BP,PA. Reciprocal changes plus a station offset difference would give
zero. The sum is −.000177995. Divide each difference first by its own
blank distance to test station gains instead. The sum is −.000233966,
whereas even independent sender and receiver gains per station give
zero by telescoping their log derivatives. The tests include artificial
drifts that pass each corresponding cancellation. Averaging the directions
removes antisymmetric perturbations. The mean AB plus BP minus AP has
slope −.008656728, impossible for distances satisfying the triangle
inequality at this saturated blank. This last test assumes no residual
symmetric station error. Simultaneous gain and offset changes, path-
dependent clocks and receiver distortions are outside these exclusions.

At fixed ideal blank, 10⁻⁸ absolute error per assembled complex live
sample costs at most 3·10⁻⁵ in each sum. Apply the slope formulas with
|e₀|=|h₀|=2⁻ᵈ/√2 and next magnitudes √(1+d²) times as large.
These are required tolerances, with no sample precision presumed.
The effect is on one pair of paths. Its source sensitivity is compatible
with scattering on unchanged contacts. A common proper length,
gravitational redshift and pull remain uncalibrated.
