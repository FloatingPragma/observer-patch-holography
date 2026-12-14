# Can all nine reports recur one place over?

**Yes, occasionally.** After 13 free counts a pattern filling holders 0 through 8 can recur on holders 1 through 9. In the opposite direction the first possible arrival takes 21 counts. Every one of the 36 tested patterns on each guide recurs in both directions. The earlier [median crossing](whole_move.md) required one rank to move. Here all nine occupied ranks shift one place, with the same charge at each rank and the same three even exchange signs.

[Integer receipt](mobility_probe.json) · [Calculation](mobility_probe.py) · [Independent propagation](test_mobility_probe.py) · [Low-line comparison](mobility_probe_low.py)

## 2a · What is recorded

Use the [mobile N and P guides](../row_14/mobile_charge.md) from 1557806147 to 1557806862 in receipt order. These are simulated follow-ups to the Level 202 radius 7,904 wiring, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep 1557806145 parked on the left, zero exterior, parked faces, the common colour chart, all electric writes and matched continuing records including waits. Use the registered visits C (4,8,0), D (3), A (6,2), B (7,1,5) from just before C. The numbers are left endpoints. For the first passage no intervention occurs after release until the chosen terminal stop.

Give the holders the same [three even-sign question](whole_sweep.md) and record the complete charge layout and vacancy. In receipt words 1 means a colour, 4 an upper, 5 a lower. Each occupied triple has two colours. Both end ranks are colours. With the three even signs these conditions exclude every [contiguous singlet split](singlet_cuts.md) at that reading. Within the signed sector the successful colour ray is unique. There are 12 layouts per location of the minority charge. Prepare a sharp successful word with the hole at one end. Record success only when the opposite end is vacant and the entire word and signs repeat. Include every attempt. No observer labels individual colours.

| Vacancy at launch | Shift of occupied ranks | First possible stop | Probability for the identical word and signs, every sharp launch |
|---|---|---:|---:|
| 9 | right | 13 | between 10⁻⁸ and .000044 |
| 0 | left | 21 | between 10⁻⁸ and .000044 |

These broad bounds span both guides. The best rightward N example, 151511141, exceeds .0000436. A detector with absolute probability error below .00001 resolves that comparison against blocking link 4 while keeping its electric wait. One count early also gives exactly zero. The smallest probabilities require much finer resolution. No finite sample at this precision is claimed.

### How much comes from the preparation?

On fresh trials launch the two [low lines](../row_14/mobile_charge.md) or any mixture or superposition, then make the initial sharp record before C. Count all misses at both records. For each of the 36 words take its projection row on the two lines, multiply by the corresponding first-arrival amplitude and stack those rows. The squared least singular value gives the minimum joint probability. A free lead-in by complete sweeps changes column phases alone.

| Guide, direction | Minimum first success | Minimum joint success |
|---|---:|---:|
| N right | .003284 | 3.35 × 10⁻⁸ |
| N left | .003239 | 2.46 × 10⁻⁸ |
| P right | .001992 | 2.25 × 10⁻⁸ |
| P left | .001435 | 5.10 × 10⁻⁹ |

These are rounded numerical predictions using unrestricted native propagation. A conservative bound follows even without resolving the smallest joint rate. Give the two low columns a combined operator allowance .00001 including propagation to C, covering the [N calibration](steady_pair.md#selecting-and-checking-the-two-lines) and [P calibration](../row_14/mobile_charge.md#verification-of-the-finite-comparison). The first projected norm remains above .037 on either guide. Combining with the integer lower bound gives more than 1.36 × 10⁻¹¹ per original launch. The initial measurement can take the guide out of the low lines.

### A stronger transfer statement without a final tag test

Retain only arrival of the vacancy. Its first possible route is unique. Each link opens once every four counts and the next link opens within three. Missing any opening delays the final arrival. The calculation also counts possible vacancy histories at each step and verifies uniqueness at arrival. Conditional on this route the other disjoint exchanges are unitary and the forced hop acts by a permutation with diagonal complex weights. The nine occupied ranks can rearrange internally. For each hop let f and g be the cut in thirds before and after the exchange. Its squared transmission is

    h = [(π/4) sin(ω)/ω]²,    ω² = (π/4)² + [(f²−g²)/216]².

The cut has magnitude at most 6 and changes by at most 3. Hence |f²−g²| ≤ 27 and .487 < h ≤ 1/2 by the monotonicity of sine and of sin(ω)/ω on this interval. Multiplying the bounds for nine forced hops gives

    .00154 I < K†K ≤ I/512.

This holds for the entire packed sector of 252 layouts times five colour directions per guide. K maps the launch into the opposite packed register including writes. The bound applies to coherent inputs and arbitrary mixtures. It implies a test of motion with a private signal. Use the [two-copy comparison](move_memory.md#why-a-classical-substitute-fails) on any orthonormal packed pair. Require both arrivals and measure the odd exchange of both output registers. For equal inputs the probability is zero. For orthogonal inputs the determinant of the two-input compression of K†K divided by two exceeds .00000118. With the six private settings a classical replacement of either signal would obey p(orthogonal) ≤ 2 p(equal). Errors below .00000039 on each mean preserve the distinction. This supplied comparison uses all arrival outcomes regardless of final tags. It tests a different question from exact word repetition.

## 2a · Return without a second launch

**All 144 sharp trials allow the same pattern to return after an opposite vacancy report.** Keep the original counts. At 13 or 21 ask just whether the vacancy reached the far end. On a fresh trial each time, require yes and the original packed word and signs back at the initial holders at count **37**. Let every appointment run. There is no preparation, feed-forward or change of calendar at the turn. The next three counts D, A and B cannot move an end vacancy but do evolve the internal register. The earliest reverse leg therefore takes 24 counts after a rightward shift or 16 after a leftward one.

* Recording only the vacancy at the turn gives joint return probability above **1.2 × 10⁻¹¹** per sharp launch throughout the grid. Internal rearrangements interfere.
* Ask instead for the entire shifted word and signs at the turn. On success the pattern fixes a unique internal ray, so the next passage starts on that ray by the measurement itself. Each subsequent reversal with the same word and signs has conditional probability above **9 × 10⁻⁹**. Every finite string of these readings is possible, with losses. The probability of k consecutive passages is at most (1/512)ᵏ. Infinite repetition has probability zero.
* With only vacancy records at the endpoints the bound on K applies again to every internal direction. The extra three counts act unitarily within the packed sector. For k consecutive passages starting at release the probability of all k opposing vacancy answers exceeds .00154ᵏ. This control does not require any word or signs at those stops.

### Does that amplitude matter without reading the turn?

For a completely free run measure only the final return of the original word and signs. On separate copies insert a supplied minus phase if the opposite end is vacant at the turn. Leave no mark. Let r be the free amplitude and v the amplitude through that vacancy. The changed return amplitude is r−2v. Thus the difference in measured probabilities equals 4 Re[(r−v)* v], including interference with every other vacancy history. A classical mixture with unchanged routes and probabilities, insensitive to this phase, predicts zero.

| Initial direction | Word | Free minus phase-flipped probability, per million |
|---|---|---:|
| N right | 115411511 | −28.77 |
| N left | 115115141 | −13.54 |
| P right | 151114411 | −6.07 |
| P left | 114114511 | +16.80 |

These controls were chosen after inspecting the differences. Each absolute contrast exceeds **5.6 per million**. An absolute error below two per million in each frequency suffices. The free trial has no observed intermediate history. This test establishes sensitivity to the coherent alternative in which the complete occupied interval shifts, even with the internal word unresolved at the turn.

[Round-trip receipt](mobility_probe_round.json) · [Calculation](mobility_probe_round.py) · [Independent forward controls](test_mobility_probe.py)

Advance the initial ray to the turn and propagate the final question backwards to the same stop. Their inner product gives r. Restricting both to the opposite vacancy gives v. The reverse column alone evaluated against the shifted ray gives the conjugate reverse passage amplitude. Use the [integer bounds](#integer-bounds-and-replay) below with at most 78 factors. Each leg has error below .0000125 including an extra complex dot rounding. Both exact projected norms are at most 1/√512. Thus the errors on r and v are below .0000251 and .00000112 respectively. The computed moduli of v exceed .0000046. Those of the reverse amplitudes exceed .000108. For the four phase comparisons the stored moduli of v and r−v are below .00034 and .041 respectively. The product bound gives less than .23 per million error in the difference before display rounding.

## 2b · What motion and energy can the holders infer?

On each exact word repeat the occupied centroid moves one link. The change of charge dipole along the numbered links is the signed shift times total charge, zero for N and ±1 in e-link units for P. Compare the nine pre-visit squared cuts divided by 108 on the two sharp records. Moving right leaves all eight interior cuts unchanged and replaces a vacant right exterior cut by the left field of the parked compensator. The electric contribution therefore changes by **0 on N and +1/12 on P**, reversing for left motion. These are radians per visit. The same parked offset cancels. It would be incorrect to use that difference as kinetic energy. The test excludes neither unrecorded breakup and reunion nor other exchanges of work.

The two arrival delays depend on the visit order. A link is a calibrated rank displacement on these guides. No absolute length, inertial mass, baryon identity or 3+1D free trajectory follows. The supplied preparations, isolation, endpoint measurements and optional joint detector are part of the test. A proof of uninterrupted binding and a mechanical threshold would require further comparisons.

## Integer bounds and replay

The [integer contact construction](whole_sweep.md) bounds each local factor in operator norm to 10⁻⁸ including final rounding on the 2³⁰ grid. The first-arrival projection has norm one. For a single column the two-component rounding of 12,600 entries costs at most 159/2³⁰ per factor. With at most 69 factors, induction bounds the total error by 69 times (1.01 × 10⁻⁸ + 159/2³⁰), below .000011. Each stored first-passage amplitude divided by the grid has modulus between .000111 and .006622. Subtract or add .000011 before squaring. Amplitudes omit the common parked phase. The independent tests retain all vacancy histories and use the original colour basis.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mobility_probe"
.venv/bin/python -B -W error -m "$m.mobility_probe_low"
~~~
