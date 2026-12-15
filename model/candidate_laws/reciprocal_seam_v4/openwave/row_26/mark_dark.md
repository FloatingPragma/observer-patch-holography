# An independent two-write price on the compact pulse

**The sum of the odd contact rates on the idle matching gives the limiting pulse energy.** A second colour can read it in two writes. Its extra clicks are a scattering effect even on a fixed calendar.

[Raw slopes and comparison](mark_dark.json) · [Calculation](mark_dark.py) · [Replay](test_mark_dark.py) · [Signed source and action](mark_limit.md) · [Echo of the same launch](mark_echo.md)

## 2a · A detector that is dark on the blank

Use the signed preparation on the E and D paths with the same exterior, zero flux and equal charges of 1,2,3. At the central sweep, just before A, choose disjoint four-home blocks starting at even positions. For example, take D1542…1545 at sweep 360 in the N=960 comparison. These are simulated follow-ups with supplied coherent controls. Within a block call the positions 0,1,2,3.

* If both end colours are 1, place a single 3 there in the superposition of left and right placements with amplitudes (1,i)/√2. Otherwise assign zero for this block and keep the trial.
* After the untouched visits 01 and 23, then 12, home 1 asks for colour 3. Other second visits do not enter its past. Keep misses.
* Use both offsets of the block partition, shifted by two sites, with equal probability. Cover the support and an empty buffer. Take the union of clicks over the path. Test E and D separately on fresh copies.

Write a=(1−i)/2, c=(1+i)/2 for stay and exchange. The blank gives amplitude c(a+i c)/√2=0. For the colour 2 amplitudes x,y at 1,2 the click leaves amplitudes

    (c³/√2) (−x, x−y, y)

for the remaining 2 at 0,2,3, before irrelevant second visits. Thus the click probability is (|x|²+|y|²+|x−y|²)/16, also for vector-valued x,y carrying spectator records. Checking the two ends does not disturb the required inner coherence. Two blocks cannot click because there is at most one 2 and each click annihilates the no-2 subspace on its four inputs. The [tests](test_mark_dark.py) replay two simultaneous probes including the intervening edge.

Let b be the occupied probability slope on a pair of paths, measured by a separate colour count. Let Jₙ be the **sum** of the odd probability slopes on every B link of both paths at that stop, before any probing. Each is |x−y|²/2 per unit load and can be independently checked by 1−2 Pr(equal) in a common random basis from four mutually unbiased qutrit bases. Its exchange generator is π/2 times that projector in radians. The next active matching is A. B is the just-completed matching and preserves its own odd rates. No retiming is required.

Each B pair occurs in exactly one offset. For zero-load slopes d on the two paths,

    Jₙ = 16(d_E+d_D)−b,              each d ≥ b/32.

On the full angular menu use the union across all pairs. Each individual click effect annihilates the blank, has no interference with it and contributes its weight times the stated slope. Multiple pairs clicking costs second order. This avoids the fixed-subset limitation of the echo, at the expense of probing the entire menu. At finite strength ξ on a single pair the probability is ξ d/(1+ξ b). At zero load the derivative of the **mean number** of clicking pairs also works. All quantities refer to the specified signed preparation.

## Why 2N Jₙ tends to the independently measured M

Here N counts sweeps per delay unit. Use the [two integral moments](mark_limit.md) on the centred even primitive g. In that normalization the central energy is E=M/2. At the central stop the occupied vector Φ has amplitudes from summing the propagated profiles with weights √π gⱼ. Its squared norm is b. Write F for the joint sweep. Then Mₙ=−N Im⟨Φ,FΦ⟩, independently read from two-pair sign agreements. We show

    2N Jₙ = Mₙ + O(1/N)

for fixed smooth compact profiles, with enough blank padding for the packet and two visits. This is a statement about these slopes. Jₙ need not be conserved away from the comparison.

On one path the [sweep](../row_28/guide_current.md) at cell momentum k has eigenvalues exp(−iθ), −exp(iθ), with u=sin θ=(1−cos k)/2 and 0≤θ≤π/2. The first projector is (F₁+exp(iθ)I)/(2cos θ), with F₁ the one-path sweep. Its expectation on the normalized even cell vector equals 1−p, where

    p = [1−(1−u)/cos θ]/2 = θ/2 + O(θ²).

Its trace against the B odd projector is p by the same matrix multiplication. Thus the high branch has launch weight p and odd rate 1−p. Both E and D start along the even vector, with an extra scalar multiplier for D. Isolated degeneracies have zero Fourier measure. Infinite-path calculations here are exact on the padded support.

The zero-sum bound on the [launch norm](mark_limit.md#the-actual-collective-launch) also applies to the sampled first and second differences of g multiplied by N and N². Their smooth norms are uniformly bounded by the integral representation of differences by derivatives. Hence ‖(F−I)ʲΦ‖=O(N⁻ʲ) for j=1,2. Mixed low-high branches have phases at least π/2 from zero, so discarding them costs O(N⁻²) **in norm**, also in any bounded quadratic reading.

On the two remaining branches put z=θ₁+θ₂. Their joint phases are ∓z. For the same nonnegative Fourier density W, their weights are W(1−p₁)(1−p₂) and Wp₁p₂. Indeed the pulse Fourier sums at ±z are conjugate since g is real. The B score is a sum of two one-path operators and has no cross matrix element between these branches. Its integrand divided by W is

    (1−p₁)(1−p₂)(p₁+p₂)+p₁p₂(2−p₁−p₂)
    = p₁(1−p₁)+p₂(1−p₂) = z/2 + O(z²).

The corresponding integrand for Mₙ/N is sin z (1−p₁−p₂)=z+O(z²). Finally ∫W z²=O(N⁻²) by the first difference bound since (1−p₁)(1−p₂)≥1/4 and z≤π. This gives the stated error. The conversion uses the same independently fixed sweep scale as the sign experiment.

| Width | N | d_E | d_D | 2N Jₙ | Mₙ from signs |
|---|---:|---:|---:|---:|---:|
| 1/80 | 960 | .004758 | .005163 | 26.6183 | 27.6244 |
| 1/80 | 10240 | .004574 | .004616 | 28.2316 | 28.3972 |
| 1/160 | 10240 | .004595 | .004679 | 56.1206 | 56.7519 |

The separate occupancy subtraction matters. A common absolute slope error ε in b and both d costs at most 66N ε in the price. The 1/80 launch at N=5120 and the 1/160 launch at N=10240 have identical raw slopes and a factor two in the calibrated prices. Conjugating the entire experiment leaves the dark rates unchanged while reversing the signed current. Use the independently oriented lag in the sign comparison. Reversing only the pilot phase spoils the blank cancellation.

## 2b · What this controls

On a fixed blank input and fixed finite apparatus, a differentiable change of a coherent propagation amplitude alone gives zero probability derivative at a dark port. Here the occupied component enters in amplitude at order √ξ. It changes the response with no change to the calendar. Noise, uncontrolled loss or a nondifferentiable pilot response can also defeat the null. Neither source clocks nor tap indices assign a physical spherical area. No motion, gravitational strength or stationary area response is inferred from the dark clicks.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_dark` from the repository root.
