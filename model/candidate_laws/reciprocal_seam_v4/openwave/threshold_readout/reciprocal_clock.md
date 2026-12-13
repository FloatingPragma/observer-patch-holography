# Why does reversing the probes change the four-count response by a factor of three?

**The same signal has three possible starting offsets in one direction and only one in the other.** Matching the elapsed visits on the two cuts makes the response reciprocal. This holds at every delay on either stationary line, independently of any fit of a field equation.

[Finite phase experiment](nine_scale.md) · [Independent checks](test_reciprocal_clock.py) · [Contact order](../transfer/calendar.md)

## Two observers and a waiting link

Use the [parked nine](../row_15/nine_meter.md) on the ten holders from 1557806147 to 1557806862. These are simulated follow-ups on Level 202 radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Fix the lowest signed duration line of N or P, zero exterior, all writes and parked faces. Count aligned continuing records including waits. A sweep is four counts. Link 8 is held throughout. Its electric phase per count is 0 on N and −9/108 on P. It cancels between arms **within** either sector. The other eight links retain their electric costs even while idle.

Denote by Fᵢ the oriented cut record in thirds. Immediately after s counts apply exp(+iφ Fⱼ) at cut j. After n further counts read the mean Fᵢ on fresh copies. The [eighteen nonzero rotations](nine_scale.py) measure the derivative Kᵢⱼ(s,n) at zero. The test also propagates the derivative directly, starting from i Fⱼ times the launch amplitudes. In the common launch chart,

    Kᵢⱼ(s,n) = −2 Im ⟨Fᵢ(s+n) Fⱼ(s)⟩.

The local question is a phase intervention followed by a single terminal charge reading. This ordered product is its calculation. Reading the incoming cut sharply would change the experiment.

## Which delays agree?

Use the actual visit indices t within each sweep, starting at zero. Starting with h₀ = 0 add the sign of each adjacent difference of t. Define a second list b, starting at zero, by adding the forward adjacent difference modulo four less two. For this path,

    t = (2, 1, 0, 3, 2, 1, 0, 1)
    h = (0,−1,−2,−1,−2,−3,−4,−3)
    b = (0, 1, 2, 3, 4, 5, 6, 5).

Give each cut the index cᵢ(s) = 2 floor((s+3−tᵢ)/4) + hᵢ − 1. Then **K depends only on the unordered pair and L = cᵢ(s+n) − cⱼ(s)**. It vanishes for L ≤ d = |i−j| with n ≥ 0. These indices count local visits and align the comparison. They do not measure proper time or change a duration in the source action.

To see the first possible response, wait (tⱼ−s) mod 4 counts until j acts. Continue along the unique path from j to i, waiting the positive difference modulo four between successive visits. Add one to include the final visit. This gives

    n₀ = 1 + ((tⱼ−s) mod 4) + 2d + bᵢ−bⱼ,
    L = d + 2 + 2 floor((n−n₀)/4).

Indeed consecutive cuts' next visit labels c+1 differ by one in absolute value at a common stop. Following a visit by the next visit of a neighbouring cut increases the label by one. Before this chain completes the phase cannot affect Fᵢ, since it commutes with all other turns and a turn commutes with every non-neighbouring turn. At n₀ the lag reaches d+2 and retains that value for four counts. The theorem permits a zero amplitude there. Both tested lines have magnitude above .009 at every first arrival.

For the mean over four equally weighted origins write K̄ᵢⱼ(n), extending by zero to negative delays. The same list of initial waits occurs in either direction, so

    K̄ᵢⱼ(n+bᵢ−bⱼ) = K̄ⱼᵢ(n+bⱼ−bᵢ).

The physical lag needed at a given origin can also be matched exactly. Replace (s,n) on exchange of i and j by (s+tᵢ−tⱼ, n−2(bᵢ−bⱼ)), reducing the start modulo four. Adjacent cuts have one count between their contacts one way and three the other way. At n = 2 only the short direction responds. At n = 3 the possible two-step paths are j to j−2 for j = 2 through 6. At n = 4 the adjacent averages are 3/4 and 1/4 of the same first amplitude. For example K₀₁(0,3) = K₁₀(0,6) is 1.994290 on N and 3.075892 on P.

## Why the amplitude is reciprocal

Write Dᵢ = Fᵢ²/108 and Sᵢ for the full reciprocal exchange with writes. On the real signed colour basis the joint turn Jᵢ = exp[−i(Dᵢ+g(I−Sᵢ))] is symmetric, g = π/4. Use the [calendar factorization](../transfer/calendar.md#place-each-contact-on-its-own-electric-interval), moving the three idle phases on each cut to its own visit. Conjugating by exp[i Σᵢ (1.5−tᵢ) Dᵢ] turns each four-count factor into the symmetric matrix

    Gᵢ = exp(−1.5i Dᵢ) Jᵢ exp(−1.5i Dᵢ).

Assign visit m of cut i the label 2m+hᵢ, starting at m = 0. Each neighbouring pair preserves its order. Thus commuting disjoint visits permits sorting by label. Apply the finite prefix of negative labels. Starting at label zero the order now alternates between a layer A of even cuts and a layer B of odd cuts. Both products are symmetric. The diagonal conjugation and prefix intertwine every native sweep with BA up to the held scalar.

This reordering also works with the two cut insertions. Each Fᵢ commutes with the diagonal correction, every idle phase and every Gⱼ except possibly Gᵢ. Its insertion therefore lies anywhere between its preceding and next visit, whose midpoint label is cᵢ(s). Two insertions in the same commuting interval can be interchanged. One may start arbitrarily many whole sweeps earlier to keep both insertions beyond the prefix, since the prepared line repeats up to phase.

Let x be the transformed ray just before A. If BA x = λx, symmetry and unitarity give AB conjugate(x) = λ conjugate(x). But Ax has this same eigenvalue under AB. Simplicity of the line implies conjugate(x) equals Ax up to phase. Consequently complex conjugation reflects the entire trajectory across the layer at label zero, reversing each gate. Every inserted F is real, and its midpoint label r goes to −r. Reflection conjugates the ordered product expectation. Taking the adjoint reverses the order and cancels that conjugation, so the expectation at labels r,u equals the swapped expectation at −u,−r. Shifting both labels by any even integer preserves the expectation because the ray repeats each sweep. The parity of each cut label is fixed. These operations identify all pairs of readings with the same unordered cuts and lag.

**Control.** Add exp(iπ F₀/4) to the launch before the comparison. Every sharp launch charge frequency is unchanged. On N the two example responses become +.78749 and −1.76868, on P +.97114 and −2.95740. A general coherent launch need not have the reflection symmetry. Neither the reciprocal equality nor its failure identifies a running coupling.

The [checks](test_reciprocal_clock.py) cover every cut, four starts and delays 1 through 24, including all first arrivals. The first twenty delays agree with the stored finite-phase response within 2 × 10⁻⁹ in numerical replay. For a target error of 10⁻⁵ per phase-conditioned mean including apparatus, the reconstruction weights add at most .000186 to each slope. A further launch norm error of 3 × 10⁻⁷ costs at most .000044 by ‖F‖ ≤ 6 and unitarity, at fixed gates. Exact reciprocity concerns the simple stationary lines.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reciprocal_clock"
~~~
