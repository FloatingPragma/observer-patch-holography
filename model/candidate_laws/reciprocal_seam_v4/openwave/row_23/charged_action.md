# Six counts to resolve a displaced charged encounter

**3028 and 3031 can isolate a return through a different occupied bond, even with both lowers moving.** Across four resolved pitches the charged comparison changes by a factor of four. Dividing out the two measured transfers and the coherent sum over paths gives the same occupied-contact phase at all four. The fifth pitch cancels that channel. Its zero survives removal of the electric price.

[Terminal rates](charged_action.json) · [Reproduction](charged_action.py) · [Checks](test_charged_action.py) · [Independent calibration](pair_kick.md) · [Earlier two-port elimination](transfer_vertex.md)

## 2a · What the holders record

Use the [Level 4 two-lower guide](pair_kick.md) at zero bias, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. The preparation, fixed exterior with six compensating colours, coherent pulses and terminal measurements are supplied. Include the electric writes with every placement. In guide order the within-cell pairs are

    (2967,2964) (2996,2984) (3028,3031) (3030,2985) (2990,2991) (2989,2986).

Label the cells 0 through 5. P means both lowers in one cell. J means both on the bond between neighbouring cells. The holders record six continuing counts including waits, alternating A within cells and B across cells. Launch both lowers in cell 1, 2 or 3 with amplitudes exp(−iK), 1, exp(iK) divided by √3. On matched copies verify successive amplitudes a,c by reading |a|², |c|², |a−c|²/2 and |a+i c|²/2. These give the cosine and sine of K independently of the response. K is the pair phase per cell. The opposite shifts of the individual pitches cancel at zero bias.

Immediately before visits 3, 4, 5 apply phases +φ, −φ, +φ respectively on double occupation of each active bond. Leave no record of which alternative. At six ask whether 3028 and 3031 both report a lower. Record the probability p(φ) over **all** attempts at the seven roots exp(iφ) of unity. On separate copies measure just the P flag at two and four, retaining coherence within a flag. Let r be the unconditional frequency of two P answers and the same final success. Calculate

    Z(K) = mean[exp(3iφ) p(φ)] / r.

This compares two histories of the same length. No external phase of the sweeping guide enters.

## 1 · Eliminate the split alternatives exactly

Before visit four, J implies absence of P both before three and before five. A preserves P and B preserves J. Thus the terminal amplitude is a Laurent polynomial in exp(iφ) with powers −1 to 2. The top coefficient D visits P both times. Its squared magnitude is r. The bottom coefficient I visits J at the middle B and skips both returns to P. Orthogonality at seven phases gives Z = I D*/r = I/D. Recording the intermediate J flag and ignoring the result erases this interference.

In operator terms put F = BA, Q = 1−P. The part of the three-sweep first return PFQFQFP that travels through J on the middle B is P B A B J A B A P. The preparations and receiver select one matrix element. This isolates a term in the projected action without fitting the rest of the return. It leaves other intermediate routes unmeasured.

For a left and right lower at x < y the electric price is d(11+x−y). Remove the common 11d per visit. Take the short rotation g from the neutral transfer and d from the difference of the [two sharp increments](pair_kick.md) divided by two. The recorded values are π/4 and 1/12 in radians per count. For a test of the occupied contact allow an extra phase v whenever an active bond holds both lowers. The registered exchange fixes such a pair, hence v=1. Define

    h = √(g² + d²/4),    u = cos h − i(d/2) sin(h)/h,    t = ig sin(h)/h,
    a₀ = exp(id) v,     b₀ = exp(2id−2ig) u²,           w = exp(2id−2ig) ut.

An occupied pair in P pays a₀ on A. Its direct return on B needs both stays and gives b₀. The left and right rotations on separate links have opposite signed detuning. From (4,5) to (5,6) in B then A the unique route goes through (4,6). On each visit one lower stays and the other transfers, giving w each time. Reflection gives the left route. Transposition reverses the route with the same amplitude since each visit generator is real symmetric. A J pair at the middle B pays a₀. Only the two J bonds touching the final cell contribute. They see incoming sums 1+exp(±iK), so

    D = (a₀ b₀)³ / √3,
    I = a₀² w⁴ (2+2 cos K) / √3,
    Z = (2+2 cos K) exp(id−2ig) t⁴ / (u² v).

A common phase v on the two types of bonds is a hypothesis. If they instead have phases v_A and v_B, the same comparison sees only v_B/v_A² in place of 1/v.

Six is sharp for a change confined to occupied B bonds with P launch, P return, full AB schedule and these diagonal controls. A starting P cannot occupy a B bond until after three visits. That B contact remains outside P through visit five. A detector of J itself or extra routing would change this question.

## Held readings and controls

The calibration predicts the complex coefficient .09397538−.49016773i before any charged return data. The calculation evolves all 66 placements. It gives r=.0052272321 at every pitch.

| K | Unpulsed terminal rate | Re Z | Im Z |
|---|---:|---:|---:|
| 0 | .061131 | .375902 | −1.960671 |
| π/3 | .023497 | .281926 | −1.470503 |
| π/2 | .006416 | .187951 | −.980335 |
| 2π/3 | .009888 | .093975 | −.490168 |
| π | .033913 | 0 | 0 |

* Adding π/2 to the price of each occupied active pair leaves the separated sharp calibrations intact and rotates Z by i. At π even this change is invisible to the harmonic. The unpulsed rate still changes.
* An explicit routing control exchanges the first two and next two J placements with their writes at each B, leaving the fifth alone. The two selected incoming sums now use the outer J bonds. This replaces 2+2 cos K by 2 cos K and moves the zero to π/2. One constant contact phase cannot account for these records. This extra operation changes the route and is outside the native rule.
* Turning off only the electric price gives −i(1+cos K). Both releases have the same zero. If each raw terminal rate and r have absolute error at most ε=10⁻⁶ with exact settings, the error in Z is bounded by (1+|Z|)ε/(r−ε), below .00058 for the native table. This conditional bound omits calibration and phase errors. No finite sampling precision is claimed.

**Scope for OW-23.** This is a charged, finite momentum-sensitive interference measurement. The direct rate depends on the prepared aperture, and the resolved change admits a constant contact action. A common energy per lower at fixed stock cancels from Z. The six counts establish a causal minimum for this reader. They give neither a momentum threshold from the lightest charged excitation nor a physical wave number in inverse length. No running electric strength follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.charged_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_charged_action"
~~~
