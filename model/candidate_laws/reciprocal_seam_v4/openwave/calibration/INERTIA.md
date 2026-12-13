# Can a moving group be weighed by slowing it down?

**There are two ways the exact neutral group can approach zero speed.** In one family the inferred inertia is positive and additive, but the chance of fitting in any fixed aperture goes to zero for two or more uppers. The other family stays compact and has negative band curvature at zero speed. This prevents treating the positive inertia and the compact rest signal as measurements on the same branch. It is a result about these modes of this guide.

[Finite arrival experiment](inertia.py) · [All 28 settings](inertia.json) · [Independent tests](test_inertia.py) · [Exact mode construction](../../research/strings/README.md) · [Three moving replies](RELEASE.md) · [One-upper calibration](../consensus/RECOIL.md)

## The same exchange fixes the two frequencies

Use n identical neutral uppers on the alternating path. Set u = 2t−1 in the [ordered amplitude](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites), B = n²+u²−1, D = u²−n²−1. Translating all the arguments by two multiplies the amplitude by Z. One complete sweep multiplies it by λ. The supplied half exchange on every active pair implies

    Z = (D+2inu)/(D−2inu) = exp(2ik),
    λ = (B−2in)/(B+2in) = exp(−iE).

Here k is phase per path spacing, |k| ≤ π/2. Choose E in [0,π]. Put gₙ = arctan(1/n), sₙ = sin gₙ = 1/√(n²+1). Since B²+4n² = D²+4n²u²,

    sin(gₙ−E/2) = sₙ D/√(D²+4n²u²) = ±sₙ cos k.
    E_low  = 2gₙ − 2 asin(sₙ cos k)       D ≥ 0
    E_high = 2gₙ + 2 asin(sₙ cos k)       D ≤ 0.

For positive k the two u values are n cot k ± √(n² cot² k + n²+1), with the plus sign on the low branch. The branches meet at |k| = π/2, where the speed magnitude is 2sₙ path spacings per sweep. This is the fastest point used for the [finite triple](TRIO.md). The original exchange g = π/4 is unchanged. The collective coefficient gₙ was derived by eliminating the internal variables. No speed or mass fitted it.

## What happens at rest?

The lower frequency is k²/n + O(k⁴). The upper frequency is 4gₙ − k²/n + O(k⁴). In the convention E divided by seven local counts, the inverse second derivative gives **+7n/2 and −7n/2** in counts per squared link. The second sign describes a band maximum. It makes no claim of negative gravitational mass. Even the positive coefficient is a curvature in a specified ruler and clock convention.

For the lower family |u| grows like 2n/|k| as k approaches zero. Put A = n²/4+t², C = n²/4+(t−1)² and d = j(n−j). The [exact relative probability](../../research/strings/README.md#finite-relative-norm) of at least 2L vacancies in gap j is

    [(1−d/A)(1−d/C)]ᴸ.

For any fixed positive L this tends to one on the lower family for each internal gap. A packet confined to a sufficiently narrow interval about that limit inherits the same bound by Fourier orthogonality. This is stronger than a diverging mean alone. For n = 1 there is no internal gap. The upper branch instead tends to u = 0, where both factors are below one and the relative distribution stays localized. For n = 3 the mean inclusive span at this point is 3.5. These conclusions concern the infinite-guide mode family. A finite path truncates the tails.

| k | Three-upper low frequency | Low mean span | High frequency | High mean span |
|---|---:|---:|---:|---:|
| π/6 | .088690 | 34.38 | 1.198312 | 3.624 |
| π/12 | .022674 | 132.82 | 1.264328 | 3.529 |
| π/24 | .005701 | 526.75 | 1.281301 | 3.507 |
| 0 limit | 0 | diverges | 1.287002 | 3.500 |

## A finite comparison of the frequencies

Use the same [registered priority conversion](INVARIANT.md) and local clocks. At aligned index 220, holder 1557806665, take the next n+4 sites including that holder. Use n = 1, 2, 3 or 9. Supply a truncated mode v on all increasing n-tuples there and a uniform reference w over the same tuples. Normalize each separately. All other sites are vacant. Apply the inverse prefix to prepare either coherent alternative and the prefix at readout. Measure at release and after seven matched counts, on fresh copies. Arrival reports specify all n upper addresses. The reference, phase standard and occupation detectors are supplied.

For z = 1, −1, i, −i use the normalized launch proportional to w+zv. For each arrival word multiply its frequency by the squared input norm and take Σ z* p(z)/4. This is the mode amplitude times the conjugate reference amplitude at that word. Use three such measurements.

* At release take the consecutive n addresses starting two sites into the aperture.
* At release take the same word shifted two sites to the right. The ratio to the first measurement is Z.
* After a sweep take the original word. Its ratio to the first measurement is λ. Every predecessor is within the aperture because each of the two alternating layers moves each rank by at most one site. Thus the uniform reference and the exact mode equations apply to this output despite the truncated preparation.

All 28 pairs of ratios agree with the predictions within 2×10⁻¹² in the replay. A separate three-upper calculation includes outside guard contacts in the registered finite generator. The smallest input cross term exceeds .0014. With exact preparation and absolute error ε per probability, the cross-term error is at most 2ε since the four norm squares sum to eight. Each ratio phase has error at most 2 asin(2ε/.0014) when the argument is below one. The finite experiment checks local dispersion. It does not measure the infinite spans in the table. A common phase on all alternatives of the same n cancels.

## A collective field action and its limit

Restrict the effective field to the two derived branches, with common translation across a two-site cell. For each cell Fourier component multiply the sweep amplitudes by exp[−i(π−2gₙ)m] at sweep m, as in the [one-upper field reconstruction](../consensus/WAVE.md). Let Φₘ be the inverse cell Fourier transform of their sum. Its frequencies Ω satisfy

    4 sin²(Ω/2) = 4(1−sₙ²) + 4sₙ² sin² k.

With T translating one cell, vary both real components at interior stops in the action with interval term

    Lₘ = ½ ‖Φₘ₊₁−Φₘ‖² − ½ ⟨Φₘ,[4(1−sₙ²)I + sₙ²(2I−T−T†)]Φₘ⟩.

The resulting second difference gives exactly the displayed dispersion. Keep initial data on the two mode branches where the relative amplitudes exist. The projection, phase convention and overall action normalization are explicit. This describes the measured relative frequencies of the selected collective sector. It gives no independent absolute stress, volume action or conversion to MeV.

In particular, [Geometry.InternalEnergyInertia](../../../../../Lean/Geometry/InternalEnergyInertia.lean) proves the contribution of internal energy to inertia **conditional on the composite worldline action**. The derived two-branch wave action has yet to imply that premise for a persistent compact species in a reconstructed region. A different charged composite may have a different dispersion. This is why [row 15](../row_15/README.md) remains open despite a resolved collective kinetic coefficient.

[Replay and source hashes](README.md#replay)
