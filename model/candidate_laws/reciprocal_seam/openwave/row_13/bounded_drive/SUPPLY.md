# What keeps the transfer from disclosing its internal charge pattern?

The supply finishes with a slightly different energy distribution on each sharp charge assignment. The observed exchange signal can survive if those distributions overlap coherently. This calculation extends the [two-booking construction](../work_record/energy_reference/delivery/README.md) to **every individual exchange** of the [four routes](README.md). The same specification of the store covers all of them. Its tuning, preparation, bookings and controlled phases are hypotheses. No extra energy changes in clocks, controls or memory are allowed. Set any interaction energy to zero at the comparisons. All statements use the declared c4 and c5 calibration.

## A finite field subspace at each exchange

Work separates into a gradient price G and a radiative price H = Σ εⱼ nⱼ. Use the [exact chart polynomial](../radiation_exchange/spectrum.py) for the 26 positive quantum prices with 2 < εⱼ < 6. With d equal to 18 times the grounded determinant, dG is integral. At every intermediate permutation six positive units balance six negative units. Pair the six source units to six sinks. The squared norm of each unit gradient is its resistance, below six on this chart. The triangle inequality gives G ≤ 36 × 6 / 18 = 12.

Project onto H ≤ C = 28,672 once before driving. Record only pass or fail. Leave failures idle with their original work and zero score. On passage, replace each ideal displacement U of a material permutation by the unitary polar factor of PUP on the retained space. This changes the controlled gate by a bounded error on the tested inputs. It is an additional apparatus. The retained number set is downward closed, so the normal ordered displacement compresses to a scalar times a finite triangular raising exponential times a finite triangular lowering exponential. Lowering cannot leave the set and raising cannot return once it leaves. Both triangular factors have nonzero diagonal. Thus the retained block is invertible. Free rotations preserve the cutoff. [Small independent matrix test](test_store.py)

For every prefix and sharp assignment the ideal coherent packet has mean H below 17,000. The [prefix calculation](drive.py) includes every phase rotation of the incoming radiation, since its norm bound is invariant. Each conditional packet has independent Poisson mode counts. Convexity gives 2^(ε/6) − 1 ≤ ε/6 for 0 ≤ ε ≤ 6. Hence

    E 2^(H/6) ≤ exp(17000/6)
    Pr[H>C] ≤ exp((17000 − C log 2)/6) < τ = 10⁻¹⁸⁰.

The weighted tail of G+H is at most (12+C)τ since (12+h)2^(−h/6) decreases above C. For singular value s of the compression, (1−s)² ≤ 1−s². The polar error on a projected input is therefore at most the leakage of that projected input under U. The unprojected input and output have tail norms below √τ, so leakage is at most 2√τ. Including omitted vectors costs at most 5√τ per booking. With fewer than a million bookings the projected circuit differs from the ideal by less than 10⁻⁸⁰ in norm. At any prefix the energy expectation differs by less than 10⁻⁶⁴ after allowing twice the retained height times this error, the discarded high energy and the unchanged idle failure contribution.

## How one reference can pay every intermediate bill

Resolve each aⱼ = floor(d εⱼ) by rational isolation before any bookings. The integers in [the receipt](result.json) use enclosures narrower than 10⁻³², checked against both boundaries. Write a joint material and number label x as

    s(x) = (dG + Σ aⱼ nⱼ, n₁, …, n₂₆).

A reference label b has price b₀/d + Σ bⱼ(εⱼ − aⱼ/d). This is nonnegative and gives exactly G+H on s(x). Let M = C+12, K = C/2, L = 16,384. Choose coordinate margins m = (dM,K,…,K) and widths D = (dL,L,…,L). Each coordinate of s is between zero and its margin. Supply all labels from 0 through 2m+D coordinatewise. On each prepare the independent amplitude √(2/D) sin(π j/D) at m+j, 1 ≤ j < D. Its initial support has price below M+L+26(K+L)/d < 45,069.

At fixed total label implement each retained matrix element from x to y with b replaced by b+s(x)−s(y). The margins supply the entire retained block for any total reached from the initial support. Extend by identity outside the complete blocks. Under the supplied permutations the inventory class is closed. These gates are unitary within each block and conserve combined energy exactly. Cancel any known reference phases by commuting diagonal gates. The shifts telescope. The stock and field may change many times, but the final reference shift depends only on the endpoints. [Integer margins and cancellation](Store.lean)

For mean work, extend the finite reference vector by zero, then take the Fourier series on its integer coordinates. Shifts are multiplication by phases. At a fixed angle the initial system acquires a number rotation on each oscillator and a scalar gradient phase on a sharp assignment. The output rotation commutes with the energy. Thus the uniform prefix estimates above cover the integrated work on the finite reference. The physical register never steps outside its margins.

## Error on the actual two-angle comparison

The one-step overlap of a sine vector is cos(π/D). Telescoping unit shifts and using nonnegative overlaps on the product bounds the norm difference by π times the Euclidean norm of the shifts divided coordinatewise by the widths. Compare with an unchanged store by subtracting the same initial gradient label from the input and output shifts. For radiative mean at most x and decrease of steady work δ, the squared shift in width units, multiplied by L², has expectation at most

    J(x,δ)² = 6x + max(|δ|, |x−δ|)² + x/2 + (x/2)².

The rational part of the translated photon price has variance at most 6x and mean in [0,x]. The remaining squares sum to at most the second moment of a Poisson total with mean ≤ x/2. The vectors for different number labels are orthogonal. On assignment i the joint amplitude error compared with the unaltered reference is bounded by

    ηᵢ = 10⁻⁸⁰ + (22/7) [J(R²/18,0) + J(xᵢ,δᵢ)] / L.

Here xᵢ is the final upper bound from adding the release radius R to the norm of the calculated moving field. Apply the input translation bound before the unitary, propagate the cutoff error and apply the output translation bound to the ideal final packet. The closing detector on the field and stocks then preserves the distance bound. No transfer estimate is needed for the unused apparatus on the failed branch.

For each of the 648 directed exchanges let r be the [ideal distance bound](../common_motion/README.md#why-the-detector-works-after-moving) using the new motion and the unchanged detector. Align the two amplitudes by one phase. The joint distance on passage is at most r+ηᵢ+ηⱼ and each squared norm is at least 1−τ. Polarization gives an unnormalized overlap of at least 1−τ−(r+ηᵢ+ηⱼ)²/2. Sum with assignment weight 1/81. No division by successful passage is used. Recording the precise internal charge word instead would remove the interference altogether. That control separates accounting for the work from measuring every transfer on the interference copies.
