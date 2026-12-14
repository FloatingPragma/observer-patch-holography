# Higgs lead · What survives when the partner combines all directions?

**The partner detects a line at one port and its negative at the opposite port.** All 117 bright marks out of 195 do this. The coherent sum over the receiving cell vanishes. A detector adding the twelve line powers sees a positive signal. But even that detector loses the beat at the proposed gap in the time trace.

[Plan](PLAN.md) · [Addressed results](scalar.json) · [Calculation](scalar.py) · [Checks](test_scalar.py) · [Collider comparison](https://ldc.floatingpragma.ai/v4/particles-bosons.html#v4-marked-bond)

## The records

Use the 39 pairs in the [input panel](inputs.json) at Level 202, radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, sharp electric shot zero. Manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive identifies each opening, with ports s at the source and t at its partner. For example, 1442341204 uses 0 facing 3 on 1442341236. The [marked-bond apparatus](https://github.com/muellerberndt/large-defect-collider/blob/42d5c50/science/reciprocal_seam_v4/BOSONS.md#higgs) supplies the exchange on two twelve-port cells. The following are simulations on copies.

Prepare the same compact source as the Collider. Swap the amplitudes on one of the five bonds touching s. Test all five and keep every result. Read the partner relative to a common phase reference on separate copies. A balanced comparison to a reference directed at one port gives that port's complex amplitude from the two output probability differences with reference phases 0 and π/2. This requires a coherent reference and erasure of any other path label. Use either the facing port, its opposite, or a coherent combining port with uniform weights 1/√12.

On the partner fit the eight known exchange frequencies at exposures 1 through 12, then check exposure 13 separately. The line of interest is Λ = (5+√5)/2 relative to the starting frequency 3. The difference is .618034 in apparatus units.

| Reading | Smaller bright mark | Larger bright mark |
|---|---:|---:|
| Absolute Λ amplitude at t | .052222 | .104444 |
| Uniform Λ amplitude | 0 | 0 |
| Sum of twelve Λ powers | .010908 | .043634 |
| Cosine coefficient at the gap in the intensity at t | .007538 | .030150 |
| Same coefficient on the opposite port | −.007538 | −.030150 |
| Uniform amplitude at exposure 1 | .019020 | .038039 |
| Uniform amplitude at exposure 1 with quarter coupling | .005963 | .011925 |

The line and beat rows apply at both tested couplings. A uniform reference gives unit response in the combining port. Each pair has two smaller marks, one larger and two dark. At the example source the neighbours in order are 1, 5, 7, 10 and 11. Their signed input amplitudes times √12 are 0, −1, 2, −1 and 0. Cutting the connection leaves the partner silent. The unmarked launch has zero source amplitude on the connection throughout.

## Why the line has this sign

Let A be the adjacency matrix of the thirty bonds, O the opposite-port permutation and J the all-ones matrix. The home operator is H = (5I−A)/2. The chart gives A² = 3I−2O+2J and A(I+O) = J−I−O. The two home projectors are therefore

    PΛ = (I−A/√5)(I−O)/4
    P₃ = (I+O)/2 − J/12.

The preparation at 3 is even and has zero sum. Requiring silence at all three mouths leaves three opposite pairs available. Project the first available port onto their zero-sum plane and normalize. The pair values times √12 are 2, −1, −1. The [tests](test_scalar.py) also reconstruct this preparation by a null space calculation.

The joined operator is H ⊕ H + w bbᵀ/2 with b = (eₛ,−eₜ). At either home line, projection of the eigenequation onto its home eigenspace forces the two gateway amplitudes equal for w ≠ 0. Indeed P eₛ and P eₜ have positive norm. Conversely this equality suffices on the two home eigenspaces. Projecting a source-only input x onto that intersection gives the partner vector

    y = (P x)ₛ P eₜ / (2 Pₜₜ).

Let a be the source amplitude on the selected neighbour before swapping. The two facing amplitudes are (1+1/√5)a/8 at Λ and a/4 at 3. Relative to t, the Λ amplitudes by graph distance 0, 1, 2, 3 are 1, −1/√5, 1/√5, −1. The facing port and its opposite each have one quarter of the line power and each of the other ten ports has one twentieth.

## A stronger intensity check

Any linear combination invariant under the cell's proper rotations weights the twelve ports equally. It annihilates the Λ line. A phase-insensitive quadratic reading y†My invariant under the same rotations also loses the **beat** between Λ and 3. The ordered pairs of ports fall into four rotation orbits by distance, as verified by the permutation check. Thus M lies in the span of I, A, AO and O. Each commutes with O. The cross term links an odd vector to an even vector and is zero. A directional reading at t retains twice the product of the two facing amplitudes as its cosine coefficient.

No other pair of frequencies supplies this beat at either tested w. For the joined operator multiplied by eight, the [exact polynomial check](test_scalar.py) forms the square-free characteristic polynomial F. The monic gcd of F(x) and F(x + 4(√5−1)) is x−24. Transitivity makes any gateway equivalent for this spectrum. All frequencies lie in [0, Λ+1], too narrow to alias a second difference to this gap at integer exposures.

The fitted rows at 3 and Λ have absolute coefficient sums below nine. With exact frequency calibration, absolute complex error 10⁻⁵ per exposure gives less than .00009 error per fitted amplitude and .000046 per facing cosine coefficient. This bound excludes phase drift and miscalibration of the apparatus.

## What this says about a Higgs assignment

The native isolated pair has a separate gap of √(π²/4 + 1/144) = 1.573005259 radians per matched count. The calculation checks the eight flip rates for every pair using its own initial electric reading and signed write. No calibration equates this clock with an auxiliary exposure. No native gap change from the marked pulse has been measured.

The selection rule concerns one receiving cell with no retained direction in the analyser. The facing port itself supplies such a direction. A source reference, higher order response or a different field coupling can give other results. Port permutations have no demonstrated correspondence to physical spin. The apparatus explains these readings without identifying or excluding a Higgs excitation. The marked drives are one design and add no species evidence. Omitting them also leaves the [checklist](https://github.com/muellerberndt/large-defect-collider/blob/42d5c50/science/electric_catalogue/RANKING.md) at 0/5 for this lead.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.slice202.bosons
.venv/bin/python -B -W error -m "$p.scalar"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_scalar"
~~~
