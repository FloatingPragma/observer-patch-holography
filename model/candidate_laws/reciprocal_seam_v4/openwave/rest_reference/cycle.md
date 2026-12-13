# What pays for an electric impulse?

**The electric price lost on a sweep does not equal the gain in the balanced guide's phase energy.** A stronger test allows every coupling among the seven holders and every dependence up to second degree on the electric offset. Four settings exclude all such conserved means except constants on the launch sector. A different source-derived comparison, the generator of a complete sweep, is conserved. Its interpretation as work is open.

[Calculation](cycle.py) · [Frequencies and phase means](cycle.json) · [Independent intervals and controls](test_cycle.py) · [One-holder test](return_bound.md) · [Inertia](force.md) · [Necessary range](reach.md) · [Twelve-holder price changes](../row_13/work.md)

## What the holders compare

Use the [same path and closed electric offset u](force.md#which-observers-and-which-impulse) from 23 through 10 on the archived Level 1 contacts. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. One sweep takes two continuing records per holder, including waits. Count from release, compare on fresh copies at the same point in the schedule, and write X = diag(−3,…,3) for the centered position of the lower.

The source generator during a visit to matching A is, in phase units,

    H_A = F X + g Σ_{j in A} (I − S_j),    F = 2u/27,    g = π/4.
    U = exp(−i H_odd) exp(−i H_even).

Each S exchanges the two positions with their complete electric writes. We dropped 6(4+u²)/108 times the identity per count, common to all seven alternatives. A calibration between settings uses the same change of circulation on every position and bypass. It must preserve the relative phases between positions. The reference comparison below assumes that identification. An arbitrary change of basis with u would change what a quadratic dependence means.

Start with equal positive amplitudes over the seven locations. Compare the change in the balanced sweep phase K₀, defined below, with the loss of the electric contribution V = 2F X. The factor two counts both visits. At u = +1 the predicted comparisons are

| Sweeps | Gain in K₀ | Loss in V | Gain / loss | Change in remaining phase |
|---:|---:|---:|---:|---:|
| 1 | .01816401 | .01449439 | 1.25317 | −.00366962 |
| 2 | .06498593 | .06362591 | 1.02138 | −.00136002 |
| 5 | .29538798 | .28798980 | 1.02569 | −.00739818 |

No single conversion factor works even for the first two stops. The separate [end launch](return_bound.md) can reject exact balance with a single terminal charge frequency under the same calibration.

## Could another quadratic price work?

Test any mean represented by a Hermitian operator

    K(u) = A + u B + u² C

in the seven physical alternatives. Entries may reach between arbitrary holders and can be complex. Conservation means equality of the initial and final mean for every launch at fixed u. Additive scalars, including a cost per stock on this sector, cancel. The test does not assume that K generates the evolution, or even that the holders already know a way to read K directly.

Take seven sharp launches eᵢ and both (eᵢ + z eⱼ)/√2 for each i < j with z = 1 and i (the imaginary unit). Use the same 49 yes/no questions for the terminal readout. These projectors Pᵢ span all Hermitian comparisons by taking real and imaginary parts. The pair questions require calibrated coherent access including electric writes. Keeping a mark of the starting or ending location can defeat them.

For each of u = −1, 0, 1, 2 the receipt stores the 49 × 49 matrix Yᵤ of pass probabilities with questions in rows and inputs in columns, scaled by 10¹⁰. Before release Tⱼᵢ = tr(PⱼPᵢ) is exact in quarters. Delete column 6, indexed from zero, of (Yᵤ − T)ᵀ in probability units to obtain Dᵤ. The sum of all seven sharp projectors is the identity, so deleting that one direction chooses a basis modulo constants. Stack the four blocks

    Mᵤ = [ Dᵤ   u Dᵤ   u² Dᵤ ].

Conservation requires the coefficient vector of A, B, C in this basis to be in the kernel of M. The 196 × 144 matrix has full column rank. Four is minimal for this class. At any one setting a unitary on seven alternatives conserves at least seven independent means, its diagonal entries in an eigenbasis. That leaves at most 42 constraints per setting. Three settings supply at most 126. With cubic dependence four independent conserved operators could be interpolated instead.

**Precision.** The smallest singular value is about .0001806301. The [integer check](../row_13/reader.py) uses floating point only to propose a left inverse R rounded in millionths. Exact products verify ‖I − RM‖∞ < .001 and ‖R‖∞ ≤ 24000. With at most 2 × 10⁻⁸ total error in each probability change relative to the receipt, including rounding, each design entry changes by at most 8 × 10⁻⁸. The residual is bounded by

    .001 + 24000 × 144 × 8 × 10⁻⁸ = .27748 < 1.

Thus the perturbed matrix remains injective. This is a required instrument precision, not an estimate of experimental sampling error. For the source calculation a second implementation encloses **all 9,604 probabilities** by directed interval arithmetic at 36 decimal digits. Every enclosure lies within 10⁻¹⁰ of its saved frequency. It uses the following block on j,j+1 with d = F/2, w² = d² + g² and sinc w = sin(w)/w,

    exp[−i(g + (2j−5)d)] [ cos w + i d sinc w       i g sinc w       ]
                          [      i g sinc w       cos w − i d sinc w ].

An idle x gets exp[−iF(x−3)]. The block follows by squaring the traceless part of the two-site generator.

**Controls.** A frozen guide fails the rank test. Replacing the two visits by exp[−i(H_even + H_odd)] conserves their sum and also fails the test. That change has another observable cost. Launch sharply at 23. At u = 0, holder 39, four links away, reports the lower with probability .0002009314 after two counts under the merged generator. The registered probability is exactly zero because each count moves a lower at most one link. Merging the generators would change causal reach.

## Why arbitrary rational dependence also fails on an unbounded ramp

This separate statement assumes that the same path can be prepared at every sufficiently large positive integer u. It is a mathematical implication of the electric rule on that domain. The four observations alone cannot establish it.

Consider any finite connected open path with one lower among identical colours, the same uniform gradient F, L ≥ 2 counts per sweep, every link visited once, fixed nonzero g and the electric price paid through waits. Allow any ordering of disjoint matchings. In this paragraph shift X to start at zero, dropping another common phase. Put z = exp(−i F). As F grows the block above gives

    Uₓₓ = cₓ z^(Lx) + O(1/F),             cₓ = exp(−ig × degree(x)),
    Uⱼ₊₁,ⱼ = (g/F) ηⱼ z^(Lj+L−t) (1−z) + O(1/F²).

Here t in 1,…,L is the visit to link j and |ηⱼ| = 1. The off-diagonal entry of the active block is g exp(−ig) z^j (1−z)/F + O(1/F²) since w = F/2 + O(1/F). Before that hop the signal waits at j and afterwards at j+1. All incident contacts on those stays contribute one exp(−ig) each to ηⱼ in addition to the hop's phase. All other off-diagonals are O(1/F) or smaller.

Suppose a nonscalar conserved Hermitian mean exists with entries rational in u, even allowing a separate rephasing of each sharp alternative at each u. Subtract its trace average and normalize to Frobenius norm one. A nonzero rational difference can vanish at only finitely many settings. The normalized diagonals have limits kₓ and F times each off-diagonal magnitude has a limit, possibly infinite, by leading powers. Neither property depends on the rephasing.

The sequence z has infinitely many accumulation points. A converging subsequence gives another limit on shifting u by any fixed positive integer, and exp(−2i/27) is not a root of unity. Apart from finitely many exceptional limits the leading diagonal entries cₓ z^(Lx) are distinct. Along any such subsequence, commutation with U and bounded norm force every off-diagonal entry of the normalized mean to be O(1/F). Thus the limiting diagonal is traceless and has norm one.

Multiply the j+1,j commutator entry by F. Products of two off-diagonals tend to zero. Taking magnitudes at each generic limit z gives

    lim F |Kⱼ₊₁,ⱼ| = |g (kⱼ₊₁ − kⱼ)| |1−z| / |cⱼ − cⱼ₊₁ z^L|,

where K now denotes the normalized comparison. The left side is the same finite number at every such limit. Squaring and clearing the denominator gives a trigonometric polynomial vanishing at infinitely many points. The first harmonic of |1−z|² cannot be supplied by the constant and Lth harmonic on the other side. Hence every neighbouring k is equal. Connectedness contradicts traceless norm one.

This excludes rational dependence modulo scalars on that domain. It allows a single joint visit with L = 1, nonrational comparisons, changes in the launch sector and energy held by an apparatus outside the guide. It does not require the actual experiment to reach large fields.

## Recover the centered sweep without comparing different exteriors

The [reconstruction](test_lift.py) takes just the real probability tables plus three source facts. Centering the electric price removes its trace. Six active contacts have total generator trace 12g, so det U = exp(−12ig) = −1. The balanced uniform input has multiplier one. Finally, increasing u by one changes the angle of every direction relative to the preceding sweep by at most 4/9 radians, in the operator distance described below.

Let Qᵢ be the dual basis tr(Qᵢ Pⱼ) = δᵢⱼ, obtained from the inverse of T. The calibrated channel sends Pᵢ to Σⱼ Yⱼᵢ Qⱼ. Therefore

    Σᵢⱼ Yⱼᵢ Qᵢᵀ ⊗ Qⱼ = vec(U) vec(U)†

with columns stacked. The principal eigenvector recovers U up to a scalar phase. The determinant leaves seven choices differing by 2π/7. At zero bias select the uniform multiplier one. Continue to −1 and +1, then from +1 to +2. Select the unique candidate with maximum absolute principal eigenangle of U_previous† U_candidate below π/7. Indeed differentiating both visits gives a path of angular length at most 2 ‖X‖ · 2/27 = 4/9 < π/7. The other six choices have angular distance at least 2π/7 − 4/9. This uses only integer settings in the observations.

For a probability error at most 10⁻⁸ per table entry, the operator on the left changes in norm by at most δ = 25 × 49 × 10⁻⁸. To see the frame bound, for a Hermitian input subtract half the sum of the two diagonal readings from each pair reading. This recovers each real and signed imaginary part. Squaring with (a−b)² ≤ 2a²+2b² and counting six pairs per diagonal bounds the squared Frobenius norm by 25 times the sum of squared readings. Applying the inverse frame on both sides gives the stated bound.

The rank-one eigenvalue is seven. Projecting the perturbed eigenvector equation perpendicular to the exact vector bounds the sine of its angle by δ/(7−δ). After aligning a scalar phase and restoring the norm, the error is at most √14 δ/(7−δ). Taking the nearest unitary at most doubles it in Frobenius norm. Correcting the determinant by the mean angular error at most doubles that angular bound again. Each recovered sweep is within .00003 radians in operator distance of the correct lift. Even twice that is smaller than the .00435 selection margin. The test rejects a substituted idle sweep and a fully depolarized output.

This construction eliminates the need for an extra absolute phase measurement **within the stated centering convention**. It does not measure a phase common to every launch. The detector still needs a consistent relative calibration of position alternatives at the different settings.

## A source action that does conserve a comparison

For the measured seven holders take Kᵤ = i log U with eigenphases in (−π/2, 3π/2) and U = exp(−i Kᵤ). At zero bias the [free phases](../consensus/RECOIL.md) are 2g − 2 asin(sin g cos(jπ/7)), j = 0,…,6, inside [0,π]. Interpolating the slope mathematically from zero, the norm of the derivative of each visit with respect to F is at most ‖X‖ = 3 by differentiating its exponential. The two visits bound eigenphase motion by 6|F| ≤ 4/3 < π/2 through |u| ≤ 3, including at crossings by restriction to the crossing subspace. No branch cut is reached. The interpolation does not require fractional circulation in the experiment.

The action with integrand

    (i/2)(ψ†ψ̇ − ψ̇†ψ) − ψ†Kᵤψ

gives the exact sweep endpoints in unit sweep time. The [ordered contact action](../transfer/calendar.md) supplies the intervening visits. The logarithm gives an interpolation, with no claim of a unique microscopic continuous clock. Put Rᵤ = Kᵤ − K₀ − V. Commutation gives ΔK₀ + ΔV + ΔRᵤ = 0 for every launch. No coefficient has been fitted to the losses.

To read the mean on a fresh stop, obtain the 49 means mᵢ = tr(Pᵢ Kᵤ) from the recovered sweep and specified logarithm, or calibrate them with a mode analyser. Solve T α = m. Then α dotted with the 49 terminal yes frequencies gives the mean at the stop. The tests verify this reconstruction independently on the uniform launch through five sweeps. The frame calibration, branch and stock convention enter this positive construction. The rank exclusion above needs none of those phase-energy assignments.

A conserved phase by construction does not identify an independent source of work. Compare the same change with a second system receiving the transfer, including the cost of changing the active pair. A constant price per conserved stock still leaves all these comparisons unchanged. Neither absolute rest energies nor a modification of the registered rule follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.cycle" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_cycle" "$m.test_lift"
~~~

Omit `--mounted` for the deposited chart.
