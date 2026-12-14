# Could the marks be light between comoving observers?

**The same signals fit a static space and an expanding space.** Treating them as direct rays on a round geometry puts a lower bound on the span of each clock. A closed de Sitter reading runs out of conformal time. A separate comparison bounds growth if one observer's ticks are uniform in proper time.

[Observer records and calibration](../row_27/direct_marks.md) · [Receipt](comoving_marks.json) · [Calculation](comoving_marks.py) · [Checks](test_comoving_marks.py) · [Separate Level 202 comparison](scale_window.md)

## What the stations compare

Use both groups of four stations on the Level 3 follow-up. Each directed path has the same first bin on repeated launches. Sides take three records and diagonals six, with the stated release alignment. The stations agree which marks were sent and received. The test assumes no global tick.

Try a comoving interpretation with metric a(η)²(−dη²+dΣ²). With light speed one a shortest direct ray takes the same conformal time as its spatial length in dΣ. This gives a comparison coordinate η for each observer's record boundaries across trials. Require launch at those boundaries and the first marked bin to contain the arrival. Allow fixed nonnegative emission and reception lags in conformal units. A fixed lag in local proper time need not meet this condition.

## How long must the clock run in a closed model?

Let each directed delay vary by up to 5% about its reference value, including the equipment. Average the two reference directions on each link. The [alternating sends](../row_27/direct_marks.md#compare-intervals-without-synchronizing-clocks) force each side below c times the smaller diagonal m, with c=3·1.05/(5·.95). Flat direct travel already fails. Try the simply connected unit round spatial sphere.

Convert each shortest arc d to its chord 2 sin(d/2), retaining the same station delays. These augmented chord distances satisfy the [four-point inequality](../row_27/four_clocks.md#allow-a-separate-delay-at-each-reflector). If m≤1, both augmented diagonal chords are at least 2 sin(m/2). On [0,π] the chord increases with derivative at most one, so any missing arc up to m is covered by the delays. Each side chord plus delays is still below c m. The product of the two diagonals would then be at least (23/24)² m² by the cubic sine bound, larger than the sum of the opposite side products, at most 2c² m². Thus **m>1**.

Now alternate diagonal upper arrivals from counts 0, 6, 12 and 18. Every station requires

    ηᵢ(24)−ηᵢ(0) ≥ 4·.95 m > 3.8.

The entire closed slicing of de Sitter spans only π. In the unit spatial convention the embedding X₀=tan(η)/H, X=sec(η) n/H with |n|=1 gives a=sec(η)/H and −π/2<η<π/2. See [Spradlin, Strominger and Volovich, equations 10–12](https://arxiv.org/pdf/hep-th/0110007#page=5). No rescaling of H helps. This excludes this **direct comoving interpretation of these first arrivals**. Routed signals, moving endpoints and different clocks for distinct launch arms lie outside the test.

## A bound from one uniform clock

For this separate test require exact fixed conformal delay in each direction. Suppose one station has uniform proper ticks τ. Its partner's tick durations remain free. For an early pair of diagonal launches at 0 and 5, use the strict lower bin edges. For launches at 21 and 27 use the upper edges. The remote clock cancels in each pair, giving

    ηᵢ(10)−ηᵢ(0) < Lᵢⱼ+Lⱼᵢ ≤ ηᵢ(33)−ηᵢ(21).

For a positive increasing convex scale factor, let h=a′(0)/a(0)>0 per proper tick. The ratio a(τ)/(1+hτ) is nondecreasing. Indeed a′(τ)≥ha(0) and a(τ)≤a(0)+τa′(τ) by convexity. Thus the ratio of the later to earlier integrals of 1/a cannot exceed the corresponding ratio for the tangent line. Integrating that line's reciprocal gives

    (1+10h)(1+21h) < 1+33h,   hence h < 1/105.

For a(τ)=a₀ exp(Hτ) the constraint is tighter. At H=0 it allows 10<12. For H>0 integrate dη=dτ/a to obtain

    1−exp(−10H) < exp(−21H)−exp(−33H).

The ratio of the later to earlier integrals decreases strictly with H. Its logarithmic derivative is the early weighted mean time minus the later one. Alternating rational series through orders 14 and 15 bracket equality between .008293 and .008294. Thus **H≥.008294 per tick fails**. The [near-limit example](near_limit.md) tests the other side. The bound supplies neither an absolute time unit nor evidence for H>0.

## Controls

Take four points at quarter turns on a unit sphere at height .05, each with proper time n at count n, and a₀=1.8. Direct shortest travel with no waits has arc cosines .05² and 2·.05²−1. Integrating the travel at H=0 and H=.001 gives side times between 2.82 and 2.91 and diagonal times between 5.47 and 5.65 across all launches. Both give every recorded bin in each group separately. These are supplied kinematic examples, with no field equation imposed. The tests leave the horizon area, the sign of expansion and the vacuum term undetermined.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$p.comoving_marks"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_comoving_marks"
~~~
