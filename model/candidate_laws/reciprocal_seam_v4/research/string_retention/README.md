# Will all nine tags still fit in one window?

**At any one chosen visit through layer 86, the nine positions fit inside 48 consecutive seats with probability above 95.455%.** With whole exchanges in place of the coherent ties, even 80 seats suffice less than 0.174% of the time at layer 86. The launch is the [279-seat preparation](../tie_code/PATH.md#a-second-conservative-construction). Every trial counts. These are calculated bounds for fresh preparations.

[Exact inequalities](study.py) · [Independent sums](test_study.py) · [Relative amplitudes](../strings/README.md) · [Price](../tie_price/README.md) · [Separation theorem](../tie_price/BOUND.md)

## Which records decide it?

Use the 456 enrolled seats and parked companion 1557806862 in the [path replay](../tie_code/path.py), release `20261203-electric-seams-v1`, Level 202 radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The preparation support runs from seat 88 to 366, observers 1557807060 through 1557804900. The archive supplies the links. The correlated launch, clock alignment, alternating schedule, coherent reserves, parked exterior and readout are supplied. Keep the [same ordered labels and their links](../tie_code/README.md) for either charge preparation.

On each copy, choose one stopping layer. The holders compare the occupied addresses. Subtract the first address from the last in path order and add one. This **inclusive span** covers all eight gaps at once. No reaching a specified destination, intermediate location record or accepted-outcome filter is required.

| Maximum inclusive span | Lower probability, every selected layer |
|---:|---:|
| 35 | .80596 |
| 40 | .89190 |
| 48 | .95455 |
| 56 | .97639 |
| 64 | .98446 |
| 80 | .98904 |

The bound is uniform over all layers on the ideal infinite path. The finite paths agree through 86 layers since each visit reaches at most one seat farther and two spare seats remain on both ends. These are separate terminal tests. They give no joint trajectory law under repeated measurements. Physical distances, later boundary reflections and spontaneous formation remain open.

**Control.** Replace each half exchange by the whole conditional exchange. Even starts then propagate right and odd starts left by one site per layer in the occupancy pattern. This follows by moving the occupancy bits through the full swap network, even when two occupied sites meet. With both starting parities present and launch span at most 80, final span is at least 2·86+2−80 = 94. The chance of just one parity is below .001736 by the gap calculation below. Tag order alone cannot explain the table.

## Keeping the finite launch

Use N = 9 and the [cell-normalized relative modes](../strings/README.md#finite-relative-norm) φₜ. Write

    A(t) = 81/4 + t²,     B(t) = 81/4 + (t−1)²,     D(t) = A(t)+B(t)
    s = (1+√82)/2,        d = 82/4,       u = t−1/2.

The actual launch takes φₛ restricted to span ≤80 and renormalized. The omitted squared norm ε is below .000020065 by the [rational span recurrence](../tie_code/path.py). Multiply this relative vector by (−1)ʲ wⱼ on the 100 successive first-tag cells, where wⱼ = √(2/101) sin(jπ/101), j = 1,…,100. A common phase is immaterial.

Fourier transform the first cell only. Each cell angle K has the same truncated relative launch and density |Σ wⱼ exp(ijκ)|² with respect to dκ/(2π), where κ = K−π modulo 2π. Choose the continuous string branch t ≥ 1/2. It covers the circle once, since the argument of Z decreases by 2π on this interval, with derivative −9(1/A+1/B). Its squared angular distance variable is

    X = sin²(κ/2) = cos²(K/2) = (u²−d)²/(AB).

Consequently t above s corresponds to one side of the central peak. The other side is the upper price branch. We do not assume the full launch belongs to either band.

### Exact overlap and projection error

For the relative amplitudes using the first tag in cell zero,

    |⟨φₛ,φₜ⟩|² = [1−(t−s)²/D(t)] ∏_{j=1}^8 j²/[j²+(t−s)²].

To verify this, let hⱼ(t)=j−9/2+it. In the [two-parity norm calculation](../strings/README.md#finite-relative-norm) replace A by A′ = conjugate(h₉(s)) h₉(t), B by B′ = conjugate(h₉(s)−i)(h₉(t)−i), and j(9−j) by d′ⱼ = (9−j)(j+i(t−s)). The cross-products of the two vacancy factors are then 1−d′ⱼ/A′ and 1−d′ⱼ/B′. The terminal column (1,B′/A′) remains an eigenvector with multiplier B′/d′ⱼ. The initial row is now (1, conjugate(v₀(s)) v₀(t)), with v₀(t) = (h₀(t)−i)/(h₉(t)−i). Its product with that column gives the overlap of the two first-parity vectors (h₉,h₀−i), divided by A′. Their determinant has squared modulus 82(t−s)². Divide by the two norms and use D(s)=82 to get the displayed formula. The tests sum all 512 parity patterns independently.

For 1/2 ≤ t ≤ 5.6 the squared projection loss of φₛ onto φₜ is at most 36X. Indeed it is bounded by (Σ₁⁸ 1/j² + 1/41)(t−s)² < 1.553(t−s)² off the peak. Divide by X and use

    (t−s)²/X = [(u²+d)/(u+√d)]² − [u/(u+√d)]².

The first ratio is positive and convex, so its maximum is at an endpoint. On [0,5] drop the subtraction. On [5,5.1] subtract at least (5/9.53)². Both ranges give the stated bound by rational arithmetic.

Write E for the average over κ. The sine recurrence gives E X = (1−cos(π/101))/2 ≤ (π/101)²/4. The projection distance of the truncated launch from the original relative line is √ε. The triangle inequality for rank-one projections followed by the norm triangle inequality over angles bounds the total residual norm on this central interval by

    η = √ε + √(36 E X).

The projection onto φₜ evolves by a phase at each complete period. The next even layer translates it by one site, preserving all gaps. The residual keeps its norm by unitarity. These facts are independent of the duration.

### From a branch to a span

For a fixed t and first parity, scan to the right after tag j. If the last inspected site is even, the next site is occupied with probability j(9−j)/A. For odd use j(9−j)/B. On a miss advance without incrementing j. This follows by dividing successive products in the normalized gap law. Two misses contribute the geometric factor (1−j(9−j)/A)(1−j(9−j)/B). These are conditional probabilities for calculating a terminal distribution, with no physical scans during motion.

For fixed initial parity the span increases stochastically when both A and B increase. Couple the two scans by a common uniform number for each pair of tag index and candidate site. If a later search starts farther right with smaller success probabilities, it cannot finish earlier. Induct on j. Thus for all t from 1/2 through 5.05 use the worse of the two starting parities at 5.05. Above that use the next upper bin endpoint. The control with all tags on one parity requires every gap odd. Summing two-miss repetitions gives the conditional probability product ∏(A−j(9−j))/(D−j(9−j)) for an even start, with A replaced by B for odd. Use the larger at s and divide by 1−ε for truncation.

Let H(b) be the worse conditional probability of exceeding the chosen span at b. Use b = 5.05, 5.10, …, 5.60. A bound for the mean far probability of the projected part in the central interval is

    J = H(5.05) + Σ_{b<5.60} [H(b+.05)−H(b)] P(t>b).

The projection coefficient has modulus at most one. To bound the one-sided spectral tail put θ = π/101 and x = X(b). The sine recurrence, extended by zero beyond the 100 cells, gives

    2(cos κ−cos θ) Σ wⱼ exp(ijκ) = w₁(1+exp(101iκ)).

By symmetry P(t>b) ≤ 1/2. For x > θ²/4 a second upper bound follows by integrating 1/sin⁴(κ/2) from the cutoff to π on one side,

    P(t>b) ≤ θ²(c+c³/3) / [202π(1−θ²/(4x))²],     c = √((1−x)/x).

In the central interval, far amplitude has norm at most √J + η. Outside it keep all probability as possible failure. The span test commutes with cell translation, so different angles add as probabilities. The final answer is

    P(span ≤ limit) ≥ 1 − P(t>5.60) − (√J+η)².

### Independent price consequence

The same argument gives projection weight above .99011 in this part of the continuous branch. This includes both prices. For |κ| ≤ .052 we have |cos(K/2)| ≤ .026. Even the [upper price](../tie_price/README.md#price-on-the-exact-modes) is at most 4√82(√82+9·.026)/(9·82), strictly below the [separated floor](../tie_price/BOUND.md) at y = 1−.026. Outside that angular window the lower-price side is still strictly protected except at the zero-measure endpoint.

For δ = .052 the central mass is exactly

    [δ + 2 Σ_{h=1}^99 sin(hδ)/h Σ_{j=1}^{100−h} wⱼ wⱼ₊ₕ] / π.

The script bounds the sines of the folded positive window angles by the degree 15 and 13 Taylor sums. It bounds sin(hδ) below by the degree 19 sum, choosing the upper coefficient when this bound is negative. These alternating bounds for nonnegative arguments follow by integrating 1−cos x ≥ 0 repeatedly. By symmetry only half the omitted mass can lie on the high-price side. The resulting lower bound on weight strictly below the separated floor is **.95270** in the infinite-path joint spectrum. This strengthens the earlier estimate from means alone. It is a different question from the measured span, and the probabilities cannot be multiplied. The sign price has no independent work calibration.

Run from the research root.

    m=model.candidate_laws.reciprocal_seam_v4.research.string_retention
    .venv/bin/python -B -W error -m "$m.study"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_study"
