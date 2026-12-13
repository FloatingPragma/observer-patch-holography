# What changes when the holders reverse the relative sign at the ends?

**The conserved response to stretching the visits changes. The quadratic energy of the finite wave equation stays the same.** Both results hold on the ten-holder dispersion guide with the same preparation, visits, alignment and reference. A separate one-upper calculation connects the duration response to the local exchange signs on an open path of any even length.

[Predicted rates](end_duration.json) · [Detector](end_duration.py) · [Interval checks](test_end_duration.py) · [Sign checks](test_duration_filter.py) · [Wave action](end_action.md) · [Duration calibration](../consensus/lapse.md)

## What two ends can compare

On the [Level 4 path](README.md#the-comparison) give equal amplitude to the two placements of the lower at 1207 and 1237. Compare their sum and difference, including their electric writes. Use the registered fixed exteriors for f = −1 and 0. Repeat with one neutral upper in zero field. Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6 supplies the wiring. These are simulated follow-ups. A coherent launch containing both ends and local phase comparisons are supplied.

Each holder counts continuing records from release, including waits. Choose a number of two-count sweeps by adding ten independent uniform draws from 0 through 127. Use fresh copies to ask either question before the first visit after this delay and before the second.

* Where does the holder with the lower or upper report it? Each position identifies the electric cost from the shared cuts. Use the sum of their squares divided by 108.
* On each active link ask for the odd exchange sign, including its write. Multiply each yes frequency by π/2 and add the results.

Combine the electric and sign means and average over the two visits. Measure every trial, with no restriction on returns. The last requested stop is count 2541.

| Preparation | Plus | Minus | Difference in radians per count |
| --- | ---: | ---: | ---: |
| Lower, f = −1 | .66805716 | .66870578 | −.00064862 |
| Lower, f = 0 | .83456062 | .83511490 | −.00055428 |
| Upper | .45974527 | .46040582 | −.00066055 |

Marking the end at release gives the midpoint on either sign. The two coherent launches have identical sharp position probabilities at release. Before the two supports can overlap, any operator confined to an interval meeting at most one of the two supports cannot distinguish them. Waiting permits a local reading of a comparison that initially spans the guide.

**Precision.** For two visits A then B, write U = BA. The immediate duration response is D = (h_A + A†h_B A)/2. The conserved response P keeps its compression to each equal-phase space of U. This is the unique conserved Hermitian comparison agreeing with D on all stationary inputs, by polarization. The [interval calculation](test_end_duration.py) encloses the ten distinct multipliers by residuals on ten approximate rays. Their chord separations exceed .0956. A single draw multiplies a cross term between multipliers z,w by a number of modulus

    |z^128 − w^128| / (128 |z−w|) < .0415.

The ten draws suppress all such terms. The interval calculation projects D orthogonally onto the powers I,U,…,U⁹ using their Gram matrix. These span the commuting operators by interpolation. It also projects the two preparations and checks the terminal rates independently. With ‖D−P‖_F < .732 and preparation difference of Frobenius norm √2, the finite-delay error on the difference is below 1.6 × 10⁻¹⁴ before floating-point rounding. With absolute error ε in each normalized position frequency and odd rate, centring the electric price at its midrange gives error at most 2(9π/4 + 10/24)ε < 15ε. The three contrasts resolve at ε = 10⁻⁶ with ideal preparation and calibration.

The difference equals twice Re P₁₀,₁ up to the stated delay error, numbering the positions 1 through 10. Each term acting on a strict subinterval at release has zero matrix element between these two placements. The [wave equation's positive energy](end_action.md#does-the-wave-energy-move-with-the-lower) also has zero there, because the square of a one-cell difference reaches at most two cells. No rescaling or shift of that energy supplies P for all inputs. This excludes an instantaneous sum of strictly shorter linear readings in the placement basis. It allows a record of the past, a larger local description and a preparation restriction. The comparison transmits no instantaneous signal.

## A sign calibration with one neutral upper

Keep the first layer on pairs 1–2, 3–4, … and the second on 2–3, 4–5, … of an even open path. At length two the second layer is a supplied idle count. Work in physical path order. Let X and Y be whole-matching permutation matrices on the one-upper placements, fixing unpaired positions. Put g = π/4. On this sector only one exchange can act on a given placement, so

    A = exp(−ig) (I+iX)/√2,    B = exp(−ig) (I+iY)/√2,
    D/g = I − (X + A†YA)/2,    T = iU.

For a unit ray v in a T eigenspace with multiplier z = exp(iθ), put a = ⟨X⟩ and b = ⟨Y⟩. Then (I+iX)v = z(I−iY)v. The value z = −1 is impossible by taking the real part of the expectation. Dividing by exp(iθ/2) and comparing imaginary parts gives (a+b)/2 = tan(θ/2). Also ⟨A†YA⟩ = b since B preserves Y and U preserves the ray. Polarization on every phase space gives the exact calibration

    P/g = I + i(T−I)(T+I)⁻¹.

This is the [stationary single response](../row_04/pair_reference.md#what-one-single-fixes) expressed per count. Consequently |tan(θ/2)| ≤ 1. Interfere one sweep and an equal-count hold with success operator F = (I+iU)/2. Every input succeeds at least half the time. The [local sign comparison](../calibration/INVARIANT.md#why-both-ends-matter) on this sector obeys [the one-marker identity](../calibration/RESPONSE.md#a-reduction-forced-on-the-neutral-path). Hence

    F† P F = g Q/4,    Q = 2I − (1−i)U − (1+i)U†.

**Operationally**, the mean duration on successful releases multiplied by the success frequency is π/16 times the separate sign sum on the input. On the ten holders the sharp launches at 1207 and 1236 both give success .75. The weighted duration means are .39269908 and .58904862. The sign sums are 2 and 3. Success changes the release, so using an unfiltered sign sum to price the same unmodified launch would answer another question.

**Charged control.** Use the same polynomial and hold after removing the mean electric cost from the phase and the response. On the sharp 1207 launch at f = 0 the weighted centred duration is .35578132. The polynomial gives .35555046. The unknown placement can see a different electric price in the middle of a visit. The one-upper identity does not extend by simply centring the price. The calculation checks the filtered means with the direct visit spectra. The [pair test](../row_04/paired_duration.md) shows why this conversion needs the single marker.

## How far does the duration reach?

For n even set M = 2I+i(X−Y). Factoring I+T gives (I+T)⁻¹ = M⁻¹(I−iY). M has diagonal 2−i at the ends and 2 inside, with alternating off-diagonal i,−i starting and ending at i. Let b₀ = 0, b₁ = 1 and bⱼ₊₁ = 2bⱼ + bⱼ₋₁. The leading determinants before the last row are bⱼ₊₁−i bⱼ, by expanding the final row of each minor. The last diagonal 2−i gives det M = 2(1−i)bₙ. The corner cofactor is −i. Since Y fixes the last holder,

    ⟨1|P|n⟩ = −g / bₙ.

Thus the contrast persists at every even length, with b₁₀ = 2378. Its size decays exponentially, so the required accuracy depends on length. This formula concerns duration. A [generator reproducing the entire sweep](../rest_reference/reach.md) has a separate range test.

Neither the relative delay response nor the local field energy establishes an absolute energy reference or a conserved physical stress on a reconstructed ball. In particular, a common scalar per marker cancels from the two-sign comparison.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -m "$p.end_duration" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_end_duration" "$p.test_duration_filter"
~~~
