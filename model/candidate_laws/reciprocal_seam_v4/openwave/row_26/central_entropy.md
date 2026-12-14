# Can the same pulse supply a boundary entropy at three sizes?

**The central source changes all three local entropy readings. A separate pulse can cancel the change at the inner pair. On the widest pair that same pulse then changes entropy in the wrong direction.** An exact relation excludes every common phase setting of this test and every fixed linear combination of its settings.

[Preparation](central_record.md) · [Readings](central_entropy.json) · [Calculation](central_entropy.py) · [Checks](test_central_entropy.py) · [Regional premises G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293)

A [change of analyser](area_analyser.md) can reproduce every target slope on this source alone. A second source tests that fit.

## 2a · A comparison with a measured source

Use the [six-holder guide](six_radii.md), 288–291–290–481–483–480 in index order 0 through 5. This is a simulated follow-up to Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the same exterior, matched layers, initial alignment and continuing record counts including waits. Use the exact [pulsed preparation](central_record.md) with settings and enrolment supplied. At amplitude t it gives

    B₀ + tD,    B₀ = I₇₂₉/729,    D = −J/6 on the six marker words and zero elsewhere.

J reverses marker position. Both layers preserve the preparation. The marker block has probability f=2/243. Choose its odd target with probability (1+t/f)/2, including 499/512 and 13/512 at t=±h for h=1/128. The smallest eigenvalue at the endpoints is 13/186624. The output histograms omit all earlier preparation and controller labels. Retaining them changes the entropy experiment.

Use the [2400 local settings](six_radii.md#three-regional-responses) at a B start (01, 23, 45). Choose a basis uniformly among the four common bases. Record the leader's first colour and whether it changes after the turn, including all repeat outcomes. Compute conditional entropy in nats at fixed setting and basis, then average. Deterministic skips cost zero.

For a ray P the change effect is P⊗(I−P)/2. The reference probabilities for that colour are 1/9 for change and 2/9 for repeat. The only responding slots read 23 directly. Indeed each other isolated analyser uses at most three consecutive sites. A surviving off-diagonal term requires both members of a mirrored pair. Only 23 can fit, and its contribution is unchanged by an initial turn on 23 before the idle reading. The explicit checks evaluate each slot. The three computational colour slopes vanish. Each of the nine other rays gives +1/54 for change and −1/54 for repeat. Thus the conditional entropy slope is ln(2)/24 per responding slot. The two central holders together supply 36, 90 and 140 such settings at indices 1, 2 and 3.

## 2a · An independent terminal record

On fresh copies, choose uniformly among the same twelve rays. Apply exp(iθP) to the right endpoint just before its contact toward the left. Ask the opposite holder for a hit on P after the first possible number of continuing records. Leave every intermediate contact live. Start with B on the inner and outer pairs and A on the middle pair. Reversing directions gives the same result. The phase control, ray orientations, receiver alignment and enrolment are supplied. All θ are an algebraic family. The specific −π/6 setting uses the [signed pulse angle](../row_27/port_pulse.md) with supplied basis choice.

The receiver records both hits and misses. At the uniform reference the hit probability is 1/3 for each ray. Write H for local entropy and E for terminal binary entropy averaged **after conditioning on the ray**. Its derivative equals ln(2) times the mean hit slope. Write s=sin θ and b=1−cos θ.

| Index | Sender to receiver | Counts | H′/ln(2) | E′/ln(2) | E′ at −π/6, nats |
|---|---|---:|---:|---:|---:|
| 1 | 481 to 290 | 1 | 1/1600 | s/12 | −.0288811 |
| 2 | 483 to 291 | 3 | 1/640 | −b/288 | −.0003224 |
| 3 | 480 to 288 | 5 | 7/2880 | −s/64+5b/6912 | +.0054824 |

**Calculation.** Propagate each of the six marker inputs through all 729 possible words. Pull the terminal projector back to these columns and contract against D. Conjugation by I+(exp(iθ)−1)P gives only a constant and the first sine and cosine. The unpulsed slope vanishes by stationarity. Evaluate at 1, i, −i and −1 for the phase factor. Any noncomputational ray is a common diagonal rotation of the equal superposition. Such a rotation commutes with every swap and acts by one scalar on all marker words. The receipt lists the three computational rows and this fourth row with multiplicity nine.

With launch and readout projectors scaled by three, these four calculations use exact dyadic arithmetic. After at most 13 link turns each scaled column has norm 3 and denominator at most 2¹³. The absolute sum of products per pair of columns is at most 27 by Cauchy–Schwarz, also with entrywise absolute values on these nonnegative projector matrices. Six columns at denominator 2²⁶ therefore remain below the 53-bit integer limit. A separate check propagates the actual twelve rays on both orientations at two other angles. The phase contrast vanishes before first arrival.

## 2b · What can count as area or volume?

Consider the hypothesis that the entropy of this terminal record measures a boundary response at unchanged volume, with positive finite gain at each size. Stationarity would require H′ⱼ+gⱼ E′ⱼ=0 with gⱼ>0. The table gives the identity

    E′₃ + (3/16) E′₁ + (5/24) E′₂ = 0.

It survives all common linear combinations over pulse settings. The three E′ cannot all be negative. Even if arbitrary positive gains are allowed, the exact source leaves at least one residual at least ln(2)/1600. For example −π/6 cancels the local slope per responding central slot at unit gain. Using the full inner register would require gain 3/200. At the outer holder both slopes are positive. Defining the area from the negative of H itself would force agreement by construction.

There is an independent **first-count** check. Replace the sender's colour by the ray or the uniform blank on separate copies as in the [tag experiment](six_radii.md#read-the-changes-remotely). Before first contact across the pair the receiver cannot depend on that choice. Against uniform colours the reference difference at n links is (2/3)·2⁻ⁿ, since each encounter halves the traceless change. Averaging over rays makes the blank hit exactly 1/3 on every preparation. The tagged probability changes by at most h/2 plus the preparation bound below, less than 1/48 even at five links. Thus the causal counts stay 1, 3 and 5. They do not fix the clocks' proper durations or transverse lengths. Any area estimate based solely on the unchanged counts has zero response.

A complete equal-rank projective reading on a fixed subset at a single stop also gives zero entropy slope. Its probabilities are equal at B₀ and their derivatives sum to zero. The nonzero local slope uses a specified record with unequal reference odds.

These tests constrain the proposed instruments. They leave the fixed-proper-volume premise G4 open. A spatial survey must identify the same balls and measure their boundary changes independently, with an ordinary calibration. On the [conditional regional prediction](six_radii.md#what-gravity-would-predict) the three fractional area slopes must have ratios 1, 5/8 and 35/81. No identification of this signal with physical stress, gravity or mass follows from these entropy readings alone.

## Preparation errors and finite differences

The [central return detector](central_record.md#a-separate-test-using-only-central-return-records) gives either preselected target with trace distance at most ε=153×10⁻¹², keeping all timeouts. Use it on the marker branch only, with the uniform complement supplied separately. No downstream access to its controller records is allowed. Each endpoint outcome law then has total variation error at most δ=fε≤1.260×10⁻¹². For the pulsed preparation with only sign probability r in error, replace ε by |r−5/12|/2.

Make the family by mixing the two realized endpoints with probabilities (1±t/h)/2. This controls derivatives without any assumption that an arbitrary small error varies smoothly with t. The midpoint has error at most δ and the derivative has total variation error at most δ/h. Every nontrivial conditional outcome has probability above .1 and within-setting largest to smallest ratio below 2.5, for the stated return error. Writing H′=−Σp′ log p, the term from changing p′ costs at most (δ/h) log(2.5). Changing the logarithm costs at most 10δ because Σ|p′|≤‖D‖₁=1 for the ideal derivative. The bound is **1.74×10⁻¹⁰ nats per t** for either entropy. Near an unresponsive angle the measured signs can be unresolved. The displayed −π/6 signs survive.

For the symmetric secant of entropy between ±h, preparation adds at most δ/h. The ideal central-difference remainder is bounded by h²/6 times a third derivative bound. For outcomes p+td and q−td the latter is at most |d|³/min(p−h|d|,q−h|d|)². Use nine pairs divided by four at |d|=1/54 in a responding local slot, and one pair at |d|≤1/2 in a terminal setting. The receipt gives combined bounds of 1.20×10⁻⁸ and 1.18×10⁻⁵ respectively, rounded up. These are computed probabilities. If an actual experiment controls total variation per conditional histogram to 10⁻⁷ at both endpoints, the extra secant error is below 1.28×10⁻⁵ by the same log-ratio estimate. Sampling precision must be established separately.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.central_entropy"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_central_entropy"
~~~
