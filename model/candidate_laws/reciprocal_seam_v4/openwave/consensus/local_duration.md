# Can one observer recover the changing part of the material action?

**Holder 16 needs four frequencies spanning three visits.** They determine the response to changing each visit's duration separately, the transfer to the other pair and the sign of the order-sensitive term. Two launches with identical initial probabilities on **every pair** predict different tag rates at holder 0 after one sweep, **.509215 and .477965**. A second control gives identical neighbouring pair records at every undisturbed stop, yet holder 16 distinguishes the launches by asking one binary question twice.

The measured transfer restores the part of the entropy response lost by using only a [conserved mean](duration_source.md). The balance below concerns the local exchange action. Identifying its duration parameter with a lapse in the observers' reconstructed geometry requires another comparison.

[Calculation](local_duration.py) · [Frequencies](local_duration.json) · [Matrix checks](test_local_duration.py) · [Entropy and action](area_action.md) · [Endpoint pulse](volume_response.md)

## What the three holders compare

Use the same simulated Level 1 release on 0–16–12 with three colours, a lower held at 3 and the same fixed exterior. Each holder counts continuing records from release, including waits. A visits 16–12 first, then B visits 0–16. Use separate copies for each question. A measurement made in flight changes that copy.

1. At 16 choose one of the [four colour bases](volume_response.md) uniformly. Compare the colours immediately before and after one visit. Let r₀, r₁, r₂ be the three repeat frequencies, leaving all earlier visits undisturbed. The next active odd probability after n visits is pₙ = 3 − 4rₙ.
2. At 16 choose one of the twelve colour rays uniformly. Ask whether the colour lies on that ray at launch and after two visits. Keep the two alternatives inside a negative answer coherent, and make no intermediate measurement. Let L₂ be the probability that the two yes/no answers agree, counting both yes–yes and no–no. For a check of the preparation also measure L₃ across three visits.

All these are single-holder settings. Denote the complete swaps by A, B and C = ABA on the two active pairs and the outer pair 0–12. Write X,Y,Z for their odd projectors (I−swap)/2 and J = (BA−AB)/(2i). Their expectations at launch are x,y,z,j. The alternating triple has projector D and weight d. The earlier preparation admits only P = I−D. The following inversion uses the frequencies above.

    x = p₀,             y = p₂ + (p₁−p₀)/2
    a = 24 L₂ − 16 + x + y + 4 p₁
    b = 48 L₃ − 28 + 7x − y + 4 p₁

On the admitted preparation use z = a/7. For arbitrary input use z = (3a−b)/4 and d = (7z−a)/9. Either way j = 2p₁−y−z. For example the full uniform mixture gives d = 1/27. Its responses would be misread by assuming d = 0.

**Independent checks.** Have 0 and 12 measure in the same random basis. The match rate is (1−z)/2. Alternatively compare the two terminal operations (I ∓ iBA)/2 coherently. Their probability difference gives j. The receipt checks both readings against the local reconstruction. These settings require agreement on the colour bases and the second requires a coherent routing standard.

### Why the inversion works

The registered visit to A is U_A = (I+iA)/√2 up to scalar phase. Thus

    U_A† Y U_A = (Y+Z+J)/2,       U_A† Z U_A = (Y+Z−J)/2.

In particular p₁ = (y+z+j)/2. Comparing the two equal [three-visit averages](duration_source.md#why-three-readings-suffice) on y,p₀,p₁ and p₀,p₁,p₂ gives y. For the binary experiment let T be the intervening propagator and H(T) the partial trace over 16 with identity restored there. The average of M T M over the twelve ray projectors M at 16 is (T+H(T))/12 by their second moment. Expand the two agreement effects M T† M T M and (I−M) T† (I−M) T (I−M). The cubic terms cancel. The resulting effect is

    I/2 + [H(T)† T + T† H(T)]/12.

Substitution of U_B U_A and U_A U_B U_A gives

    24 L₂ = 16 − x − 3y + 5z − 2j − 9d,
    48 L₃ = 28 − 7x − y + 15z − 2j − 27d.

The [integer check](test_local_duration.py) clears the denominators on all 27 words. The two scalar combinations are a = 7z−9d and b = 17z−27d. Marking the two colours inside a negative answer separately changes the detector, even if the mark is never read.

**Completeness.** Every operator invariant under a common colour rotation is a linear combination of the six permutations. Indeed, commuting with diagonal phase rotations preserves each colour-count sector. This also gives commutation with arbitrary diagonal scalings. By singular value decomposition the operator commutes with the same linear map applied at all three sites. On 123 its image is a combination of permutations of 123. Subtract that combination of permutation operators. The difference kills 123 and therefore every product by sending 1,2,3 to the desired three vectors. Products span the space.

The six permutations are independent on 123. The identity and X,Y,Z,J,D span them, since 6D = I−A−B−C+AB+BA. On P only the alternating block drops out. Thus four independent real means beyond normalization suffice on P and five on the full space. Fewer scalar probabilities cannot distinguish all invariant means near a full-rank reference on the respective support, by linearity in the input. This is a minimum for that comparison class. It does not recover a private orientation in colour space.

## A balance for each visit

In phase units the source generators are H_A = hI+2gX and H_B = hI+2gY with h = 5/108 and [g = π/4](../local_energy/BRANCH.md). During A the source interpolation at duration t gives

    y(t) = [y+z + (y−z) cos(2gt) + j sin(2gt)]/2,
    z(t) = y+z−y(t),         x(t) = x.

The instantaneous derivative is g times the evolving order reading. At the start and end it is gj and g(z−y). The integrated transfer at the registered duration t = 1 is

    Φ = (z−y+j)/2,         Δy = Φ,       Δz = −Φ.

Interchanging A and B reverses the definition of j. The sum x+y+z is conserved even during a visit. In this identity the outer sign is a measurable correlation, without an enrolled outer contact. A transfer of sign probability need not represent an independent store of energy.

**Recover the response of the outgoing phase to a local change of duration.** Let U be any finite ordered product of visits. In the [specified interpolation](../../research/observer_clock/ACTION.md#1-the-coherent-action-from-the-material-service) multiply the nth duration by 1+ε fₙ. Differentiating the product gives

    ⟨i U† ∂ε U⟩ at zero = Σₙ fₙ (h+2g pₙ).

This is the negative derivative of the argument of the overlap between the unperturbed and perturbed outputs. Equivalently it is minus the explicit variation of the Hamiltonian term in the action at fixed fields evaluated on the solution. The full first-order Lagrangian vanishes along that solution, so its total derivative along the solutions would give zero. The common scalar h comes from the specified source and cancels for a redistribution with zero net duration.

For the registered alternating order A,B the conserved reading q = (2pₙ₋₁+3pₙ+2pₙ₊₁)/7 uses p₋₁ = y, since a visit to B preserves its sign. Define bₙ = 2(pₙ−pₙ₋₁)/7. Then pₙ = q + bₙ−bₙ₊₁. For N visits the missing term after subtracting the response (h+2gq) Σ fₙ is exactly

    2g [f₀ b₀ − f_{N−1} b_N + Σ_{m=1}^{N−1} (fₘ−fₘ₋₁) bₘ].

This recovers the earlier nonstationary example even when every conserved reading stays fixed. On its two launches the differences of x from reference are ±.142434, while q stays 4/13. The source continuation fixes these derivatives. Only unit durations are registered. A different continuation giving the same discrete gates could change them.

**If both overlapping pair responses are counted**, normalizing their combined response to two conserved counts after removing scalars forces a subtraction at the shared holder. In odd units it is

    o = x+y−2q = (−p₀−5p₁+6p₂)/14.

This is measured at 16 and is itself the derivative for a redistribution of durations whose coefficients sum to zero, divided by 2g. Across A, Δo = Φ. Thus x+y−o stays fixed while the neighbouring response changes. That subtraction depends on history. Identifying it with a local material overlap term in a physical stress tensor is a further hypothesis. The ordinary colour entropy of 16 alone stays fixed on both controls below.

## Two distinguishing preparations

Take R = P/26. Define X′ = PXP−8R and similarly Y′, Z′. Use

    T = J/12,           W = (X′+Y′+11Z′)/60.

The Gram of X′,Y′,Z′ has diagonal 72/13 and off-diagonal −6/13. J is orthogonal to them with tr(J²) = 12. Consequently T changes only j by one per unit and W changes only z by one. These traceless directions are supported on P. Their norms are at most 1/12 and 3/20 respectively. Both signs of s = 1/8 below are allowed since (1/12+3/20)/8 < 1/26.

**Current.** Prepare R+sT. Every initial pair reduction is unchanged, since the partial trace of J over any site is zero. The phase control reads j = s. A transfers s/2 into B. On separate copies the [pulse from 12 to 0](volume_response.md) at release and again after the full sweep reads this change, since B preserves its own sign. Control rates at 0 are 1/3. The two initial tag rates are .493590, changing to .509215 for the positive preparation and .477965 for the negative one. The 1/32 separation is visible even allowing .001 error on each tag and control probability. The sweep's conserved response changes by s/7 from R, so using it as the instantaneous response misses both the zero initial change and the later transfer.

**Hidden from undisturbed neighbours.** Instead prepare R+s(W−T). Now z rises by s and j falls by s, so Φ = 0. Both x and y, and therefore q, keep their reference values. The recurrence gives that result at every stop. The preparations and gates are invariant under common rotations, so the full neighbouring pair probabilities are identical in every basis at every undisturbed count. Yet L₂ = 53/78 + 7s/24 gives .715946 and .643029. The reconstructed final slopes g(z−y) are ±.098175. Measuring the outer pair directly checks the distinction. Inserting a mark inside the negative answer changes L₂ to .706410 and .639744. This example distinguishes response to changing a duration from an actual change of the adjacent probabilities at the registered stops.

If each measured frequency has absolute error ε including preparation and apparatus, x,p₁,p₂ have error ≤ 4ε each, y ≤ 8ε, a ≤ 52ε and b ≤ 100ε. On P this gives z error ≤ 52ε/7 and j error below 24ε. Without that restriction the corresponding bounds are 64ε and 80ε, with d error below 56ε. At ε = .0001 the latter distinguishes d = 1/27 from zero. A separate uncertainty in g must be propagated into the phase response.

## What a geometry would have to reproduce

At R the [nine resolved pair channels](area_action.md) have entropy derivative ln(9/8) times the change of their odd weight. On the current path the B slope in s is zero at launch and ln(9/8)/2 after A. If these are physical regional entropies and each variation preserves proper volume with a saturated reference, [stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) requires η times the B area slope to go from zero to **−.0588915** in nats per unit s. The single-holder colour marginals remain uniform. The [shared volume restriction](volume_response.md) applies to a common scalar readable from either pair. It does not prove fixed proper volume for distinct balls or for history-based volume readers.

If the B contact action couples to a proper lapse, one count has duration τ and the same ball of volume V carries the entire response uniformly, the change of stress per unit s after A would be g/(τ V). With C = Vℓ/5 the [bulk comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159) requires |ln(9/8)/2 − 2πgℓ/(5τ)| ≤ e_b for this direction. Exact first-order matching gives ℓ/τ = 5 ln(9/8)/(4πg) = .05966958 in natural units. Likewise a stationarity error e_s permits that much deviation in the required area term. This agrees with the stationary target on a changing source. It is a condition for a survey. The experiment has no measured proper radius, area calibration, lapse coupling or conserved spacetime stress. The flux identity alone does not discharge those premises.

## Replay

Release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt checks the previous duration calculation. Omit `--mounted` for the deposited chart.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.local_duration" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_duration" "$p.test_duration_source" "$p.test_volume_response" "$p.test_area_action"
~~~
