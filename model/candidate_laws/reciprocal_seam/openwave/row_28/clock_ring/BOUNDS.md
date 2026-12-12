# What survives count error?

[Timings and exact proof](README.md) · [Clock calibration](measure.py) · [Interval arithmetic](geometry.py) · [Control calculations](test_ring.py)

## Independent hands

Each home station reads its own prompt return, delayed return and the additional eight-unit wait at the far end, with the last duration read by that far observer. Stationarity lets the experiment repeat each interval sixteen times. For each concatenation the [neutral exchange hand](../../row_27/charged_wave_ranging/clock_reader.py) uses 129 endpoints and intermediate appointments including both ends. These count trials use fresh replicas at each reading, random phase origins, two quadratures per reading and 4,194,304 trials per quadrature. The commissioned hand advances by at most two radians between consecutive samples, within the 2.5 radian aperture. A swap of the short and long timing banks is detected.

There are 32,508 quadratures on 42 directed paths. For each frequency, Hoeffding with a union bound gives absolute error at most √(log(2×32508/.01)/(2×4194304)) plus 10⁻¹² rounding. Transforming both frequencies to cosine and sine multiplies this by at most 2√2 in Euclidean norm. The arcsine of that vector error bounds the angle error. The calibrated aperture fixes winding. Bound both endpoints then divide by sixteen. Under the sampling model the resulting simultaneous event has probability at least .99. It covers the clock banks conditional on the selected design. It does not cover line selection, physical clock equivalence or systematic delays.

Assume that one calibrated hand radian represents the same proper duration at every station. With unknown station gains gᵢ the wait ratio would be g_A q_A/(gᵢ qᵢ), which still converts the remote prompt duration into A hand units. Consequently the optical rate bound and the seventh-station contradiction survive arbitrary constant positive gains. Reading Fᵢ as an inverse lapse to infer H needs the common proper-time calibration. Every prompt and delayed interval lies within .001 of the indicated integer. The difference of the delayed and prompt times at A divided by the measured far wait at i gives Fᵢ = q_A/qᵢ in [0.9996,1.0004]. Thus all the times d in A's optical units lie within e = .0025 of their table values, since the longest half-return is four. The analysis allows unequal lapses in these intervals.

## Optical rate

For k positive the matrix Gᵢⱼ = cosh(k dᵢⱼ) is a Gram matrix of unit future vectors in four-dimensional Minkowski space (time positive). Its quadratic form can have at most three negative directions. For k=0 the centred squared distances of inertial flat stations likewise have rank at most three. Uniform flat acceleration has the hyperbolic optical metric, so the first bound applies there as well.

Put y(t) = sinh²(kt/2)/sinh²(k) by continuity at zero. On the zero-sum subspace G is represented up to a positive multiplier by the table of y(d). If 0 ≤ k ≤ .59, the two nonconstant pairs for the ideal ring are both negative. The smaller absolute gap is at least φ−(φ−1)y(3) evaluated at .59, exceeding .0187. The perturbation has operator norm at most its maximum absolute row sum, bounded by

    2(y(2+e)−1+y(3+e)−y(3)) < .0164   at k = .59.

Indeed y is convex increasing in t. Its slope at t=2 is k coth k, increasing in k, and for t≥2 the slope ratio sinh(kt)/sinh(2k) also increases with k since x coth x increases. The same monotonicity applies to y(3). The four negative directions persist, excluding this range.

For k ≥ .63 even the shortest transformed diagonal divided by the longest transformed side exceeds φ. The ratio sinh(k(3−e)/2)/sinh(k(2+e)/2) increases with k by the same derivative test. In the Poincaré ball the transformed distances sinh(kd/2) equal Euclidean distances times one positive factor at each endpoint. These factors cancel from Ptolemy's inequality. In brief, inverting around one of four Euclidean points changes each of the other distances by division by its two endpoint radii. The triangle inequality of the images gives Ptolemy after clearing denominators. Take four consecutive vertices for which a longest diagonal L is one of the two crossing diagonals. If all diagonals exceed φ times the largest side a then

    L φ a < product of crossing diagonals ≤ a²+aL < L φ a,

a contradiction. This leaves .59 < k < .63.

## Recover the physical rate without choosing a centre

Use the four stations A,C,E,P. In hyperbolic coordinates about the static centre the unit vectors are Xᵢ = (cosh(kρᵢ), sinh(kρᵢ)nᵢ). With Minkowski inner product, Fᵢ is the product of Xᵢ with u = (q_A,0,0,0). In any other frame the norm is unchanged. Since these four span the ambient space, solving for the components gives

    Fᵀ G⁻¹ F = u·u = q_A² = (H/k)².

In the flat accelerated case the upper half-space optical metric is (dx²+dy²+dz²)/(kz)² and F = z_A/z. In dimensionless upper-half-space coordinates 1/z = X₀−X₃ after orientation choice. Its defining vector is null, so the same left side would be zero.

The [interval replay](geometry.py) checks all forty closed subintervals of width .001. A floating inverse R at each midpoint and trial solution y are just choices of test numbers. Directed interval evaluation bounds η = ‖I−RG‖∞ < .2 throughout, proving invertibility and ‖G⁻¹‖∞ ≤ ‖R‖∞/(1−η). With r = F−Gy, enclose

    FᵀG⁻¹F = Fᵀy + rᵀy + rᵀG⁻¹r,
    |rᵀG⁻¹r| ≤ 4 ‖r‖∞² ‖R‖∞/(1−η).

This gives .37 < H < .40 for every allowed stationary solution of the six clocks. The exact solution is inside. The computation does not assert that every choice of errors is geometrically consistent.

## Seventh station

Let a,b be the cosines at A between the directions to X and D, and to X and E. Write c for the D to E cosine at A. For either nearly additive triangle, with legs r,t and opposite length x, the cosine law gives

    1+cos = (cosh(k(r+t))−cosh(kx))/(sinh(kr)sinh(kt))
          ≤ 3e k (coth(kr)+coth(kt))
          ≤ 3e (2×.63 + 1/(1−e) + 1/(2−e)).

Here r+t−x ≤ 3e and coth u ≤ 1+1/u. On the other hand DE ≥ 2−e and |AD−AE| ≤ 1+2e, so

    1−c ≥ ((2−e)²−(1+2e)²) .63² / (2 sinh(.63(3+e)) sinh(.63(2+e))) > .11.

This follows from the first nonconstant term of the cosh series and monotonicity of sinh(u)/u. For three unit directions, the square of the distance between D's and E's directions is at most twice the sum of their squared distances from the negative of X's direction. Hence 1−c ≤ 2((1+a)+(1+b)) < .087. These inequalities cannot both hold. The contradiction concerns this direct static reading of the compared pulses.
