# Can a finite test tolerate lost or extra signals?

**Yes on the three-holder colour comparison, assuming repeatable operations without hidden memory.** Test 28 durations on fresh copies. If the two mean pass probabilities at each duration are at least .9999, the receiver’s private answer is correct with probability above .989 at **every** count through 1,099. Missing, extra and wrong answers all count as failures. Spatial interference and measurable change also survive. The calculation uses the [row 04 release](../row_04/SCOPE.md) directly. A separate random-stop test below allows memory. Neither test assumes a transfer from the [vacancy experiment](gauge_route.md) to a different background.

[Preparation and reports](gauge_duration.py) · [Receipt](gauge_duration.json) · [Independent checks](test_gauge_duration.py) · [Three-count bound](../consensus/REVIEW04.md#a-check-independent-of-the-chosen-position-mixture)

## The two tests

Use 0, 16, 12 on Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From release count each holder’s continuing records, including waits. The first contact is 16–12, the second 0–16, repeating. Use the original fixed exterior and internal readings −1, −2 in thirds on these oriented links. Start with colour 1 everywhere except for one replacement by colour 2 or 3. All labels carry the same electric charge. There are six input words.

For each duration use two equally weighted sets of six preparations.

* **Sharp.** Each location with each replacement.
* **Waves.** Each of the three equal-magnitude position waves with phases advancing by 0, 2π/3 or −2π/3 between holders, each with the sum or difference of the two colours divided by √2.

For each launch fix its target in advance. The target is the result of [registered v4](../../SPEC.md#the-local-comparison) on this launch. Each contact leaves the spectator alone and acts on the adjacent location amplitudes by multiplying the sum by 1 and the difference by −i, up to the common electric phase. The private answer c is unchanged. Let a be the resulting unit column on the three locations.

On fresh copies estimate the probability of the target by local measurements. Use the background 1 and requested c as the two local levels. Assign all other outcomes zero weight. Read the three probabilities of **only one** c with the other two holders reporting background. These form the diagonal of R. For each pair i,j retain the products of local X or Y signs in these levels only when the third holder reports background. Give all other trials zero and include every attempt. In the notation of the [local detector](../row_04/local.py),

    Rᵢⱼ = (XX + YY + i(YX − XY))/4,      Rⱼᵢ = conjugate(Rᵢⱼ).
    pass = a† R a.

The operator in this combination is |01⟩⟨10| on the pair times the background projector at the third site. Thus R is the unnormalised three-by-three block of the requested outputs. XX alone could give 1 on an equal sum of no signal and two signals. YY cancels that false reading. No restriction to exactly one output is needed. An absolute error η on each raw frequency or signed mean changes a pass estimate by at most (1+√2)η, by the maximum absolute row sum. Apply all thresholds to lower bounds after calibration, sampling and preparation errors.

The simulated mean passes are 1 in both tests at all the listed lengths. Copying the colour in the 2,3 basis gives 1 and .5. Losing one percent of launches gives .99 in both. Parking passes only two thirds of the sharp test at count one. These are predictions on archived wiring. No release record or achieved precision in the archive is claimed.

**One count already distinguishes partial exchange on occupied seats.** Starting at either active location with either sharp label, the target puts equal probabilities on the two locations in a fixed relative phase. A sharp mean of at least 1−ε forces each individual pass to be at least 1−6ε. Half the total probability on the active pair is at most 1/2. The remaining contribution must therefore be a quadrature of magnitude at least 1/2−6ε. At ε = .0001 this is .4994. Every classical mixture of whole transfers and stays from that sharp source has zero such quadrature, even if it reproduces the two location frequencies. The comparison uses a supplied calibration and no assumption of a closed output sector.

## From the twelve readings to every input

Allow a general quantum channel for a tested duration, including incorrect counts and unread records. Its isometry W on the six inputs has output components Kᵣ indexed by an orthonormal environment basis r. Collect all failure outcomes in the output space too. Write U for the target isometry and d = 6. No unitary model of the actual output is required.

In an auxiliary copy of the input space, average the d vectors |conjugate(x)⟩ ⊗ U|x⟩ with coefficient 1/√d over either test basis x. The result is the same unit vector Φ in both cases. Within each basis the vectors are orthonormal. Between bases every inner product equals 1/d, since the squared input overlaps are all 1/d. Hence the two projectors onto their spans have sum bounded by I + |Φ⟩⟨Φ|. Their parts perpendicular to Φ are orthogonal.

Apply this inequality to the unit vector formed by replacing U with W in the same average, retaining the environment. The expectations of the two projectors are the two mean passes. The component on Φ has environment coefficients cᵣ = tr(U† Kᵣ)/d. If both means are at least 1−ε, then

    ||c||² ≥ 1−2ε,      α = c/||c||.
    ||W − U ⊗ α||²_HS = 2d(1−||c||) ≤ 12(1−√(1−2ε)).

The second line is the sum of squared column errors after choosing a single common environment vector. It bounds squared operator error on every input including those held coherently with a reference. This reference is a mathematical device. The experimental launches require no second entangled system. The output can leak outside the six words, so a probe on an unrelated measured sector cannot replace these tests.

## What the duration choices buy

Require the actual release to compose at the chosen boundaries, with each tested block beginning at the first contact of a sweep. The output system includes everything that can affect the next block. Any discarded information must stay discarded. In particular, if untested electric or apparatus records can affect a later contact, one needs a larger interface or a separate argument. The bound permits leakage, arbitrary action on leaked inputs and loss of coherence. It assumes the same channel regardless of the intended stopping time. No measurements are made at the boundaries in flight.

For a sequence of m tested blocks, replace one block at a time, earliest first, by the target operation and its common environment. In each difference the incoming target is in the six-word space. The remaining actual isometries preserve the norm of the error, even outside it. The final vector difference is at most

    δ = m √[12(1−√(1−2ε))].

The probability outside the intended output is at most δ² by projection. Every effect probability changes by at most δ, since the trace distance for two unit vectors is bounded by their norm difference.

* **Decimal.** Test 1 through 9, 10 through 90 by tens, 100 through 1,000 by hundreds. Every count through 1,099 is a sum of at most three of these durations in descending order, with only the last potentially odd. For example, the untested count 1,024 is 1,000 + 20 + 4.
* **Binary.** Test 1, 2, 4, …, 1,024. Every count through 2,047 needs at most eleven blocks. The larger error accumulation needs better precision for comparable bounds.

| Durations | Deficit ε per test | Horizon | Correct private answer | Contrast in every three counts | Equal-age score | Two counts apart |
|---|---:|---:|---:|---:|---:|---:|
| 28 decimal | .0001 | 1,099 | > .9891 | > .0728 | < .0108 | > .1460 |
| 11 binary | .000001 | 2,047 | > .9985 | > .1386 | < .0015 | > .2118 |

Use the original launch from 0 with a sharp or complementary private answer. Success includes the target subspace, so its probability is at least 1−δ². For each sharp label the [three-count inequality](../consensus/Window.lean) applied to the target gives |Rᵢⱼ| ≥ 1/√32 on at least one relevant pair and stop in that window. Each quadrature at any chosen phase is a Hermitian reading between −1/2 and 1/2, so its change is at most δ. Taking the optimizing quadrature proves the contrast bound.

Use the same unnormalised block to compute C(n,k) = (1−tr Rₙ Rₖ)/2. Its equal-age value is at most [1−(1−δ²)²]/2 since one output projection has probability at least 1−δ². The [target comparison](../row_04/SCOPE.md) gives C(n,n+2)=1/4. Replacing each block in this trace product changes the trace by at most δ each, because the other block is a positive contraction. Hence C(n,n+2) ≥ 1/4−δ. All stops in a comparison must lie inside the corresponding horizon.

**Why the memory condition matters.** A hidden controller could copy the private colour coherently just after contact eleven, then undo that copy immediately before twelve. Neither list tests eleven. Every tested duration passes exactly, while at eleven the sum and difference answers each pass only half the time. This example violates composability. Likewise the error budget cannot certify an infinite duration. The comparisons test a specified motion on the supplied chart and leave the independent physical choice of that motion open.

## A check allowing memory

For the four actual private launches at holder 0 there is a second route. Allow any internal memory, including the controller above. Choose a stopping count uniformly from 1 through 1,099, independently on each fresh copy. Keep the choice hidden from the apparatus until stopping. Use the same local sign estimator for the target at the selected count. Estimate one average pass for each private launch separately. This requires every count to be accessible. It gives up the saving in distinct durations and the arbitrary-input guarantee.

If each of those four average passes is at least .999991, then **every individual target has probability at least .990109**. Indeed all failure probabilities are nonnegative and their sum for any one launch is at most 1,099 × .000009. By purifying the output and projecting onto the target, its trace distance from the target is at most √.009891. The same contrast and age arguments now give contrast above .0773 in every three-count window and a two-count score above .1505. Use the exact prepared launch at count zero. This inference requires a lower bound on the true average, including all measurement errors. It does not claim a finite sample saw every count.

The calculation checks the local estimator against the independently generated position column at every count. The copy at eleven alone would reduce the true average on either complementary answer to .99954504, failing this test despite passing all the repeated-block checks. Any clock dependence is allowed provided the same preparation and process are used for the terminal choices being compared.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.onset
.venv/bin/python -B -W error -m "$m.gauge_duration" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_gauge_duration"
~~~

Omit `--mounted` to use the deposited wiring only.
