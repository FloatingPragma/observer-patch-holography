# Two spatial probes on the charged join

**A separate spatial calibration works on the same five holders.** Observer 1950 resolves a factor of three in applied wave number without any elapsed-time measurement. The raw double-transfer signal changes. Removing the pilot motion and normalizing by the local contact gives **1/108 at both scales**, on each of two preparations. The probes together determine every diagonal price difference on these three placements.

[Terminal rates](spatial_vertex.json) · [Calculation](spatial_vertex.py) · [Checks](test_spatial_vertex.py) · [Visit actions](line_vertex.md) · [Timing control](line_timing.md)

## 2a · Measure a phase gradient independently of motion

Use Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The contacts and survey inputs come from the archive. The launches and readings are simulated follow-ups. Retain the [strict source, compensation, parked spectators, writes and coherent routes](join_memory.md) at f=−1 and 0. Observer 1950 records a lower with packed spectators outside the join. Average all eight terminal probabilities with the specified harmonic, including failures.

Take the [signed port survey](../row_26/slab.md) on the 5,113 reachable holders, independently of any charged response. Relative to 1951 its positions rounded to seven decimals define the following instrument. These use the full survey's projection around cycles.

| Holder | x | y | z |
| ---: | ---: | ---: | ---: |
| 1941 | −1.6901139 | .0232905 | .0017798 |
| 1949 | −.8156693 | −.1765863 | .0022260 |
| 1951 | 0 | 0 | 0 |
| 1950 | .8706156 | −.1854177 | −.0000709 |
| 1938 | 1.6919299 | .0632022 | −.0025481 |

A supplied local pulse adds phase φᵢ on each lower in this table, indexed 0 through 4. To **read** it, open the join once, tag the transferred lower at 1950, move its vacancy and lower to i and s by whole swaps, pulse, undo the swaps, retag and close. No free flight intervenes. Divide harmonic two by its unpulsed value. Its phase gives tᵢₛ = exp(i(φₛ−φᵢ)) since precisely this replacement distinguishes the two interfering words.

Measure t₀₃,t₁₃,t₂₃. The arguments of t₀₃/t₁₃, t₁₃/t₂₃ and t₂₃ give three successive phase increments. Require every bond increment strictly within ±π. Solve E k = increments where the rows of E are the first three successive position differences. All three directions are needed here. The least singular value exceeds .000299. Predict the fourth increment from k and compare with arg(t₂₄/t₂₃).

* Apply φ=kₓx with kₓ times the absolute first x coordinate equal to π/2 and 3π/2. The inferred magnitudes are .929403 and 2.788208 radians per survey unit. The fourth discrepancy is below 10⁻¹¹ radian. Reserve π on the same baseline for a third comparison.
* A phase increment of π/2 **per contact** misses the fourth prediction by .029499 radian. Indexing the contacts as equal spatial steps fails this control. Without the branch condition the three increments admit additional integer windings.

## Recover motion through the spatial probes

Use the [double transfer](line_vertex.md) starting with the remaining lower at j=2, where j=0,1,2 now labels **1951,1949,1941**. With both right holders occupied, pulse j contributes the relative phase

    mⱼ = exp(i(φ₃+φ₄−φ₀−φ₁−φ₂+φ₂₋ⱼ))
       = t₀₃ t₁₃ t₂₄ / t₂₋ⱼ,₃.

Keep the harmonic-three detector at one placement. After n=0…6 continuing counts, including waits, apply nothing or one of the two calibrated pulses on fresh copies. Finish with A,B for even n or B,A,B for odd n, so the registered contact order continues. Repeatability and absence of intermediate marks matter.

Form a matrix F with rows ones and the two lists m. Its least singular value exceeds .47. Each triple of complex terminal harmonics is F times the three products of incoming amplitudes with outgoing detector coefficients. To calibrate those coefficients, start at j=2, take zero or one visit according to parity, transpose 2 into each j with its writes and use the same finishing visits. A leaves 2 in place up to phase. Divide the inverted products by these three calibrations and by the [parked phase](join_memory.md) to power 2⌊n/2⌋. The odd columns are relative to their own initial A phase. This convention can shift the two visit prices by opposite scalar constants.

Recover the two actions as in [the six-count inversion](line_vertex.md), using a common principal lift within ±2.2 radians per adjusted gate. Subtract the single-transfer pilot at −3−f. Both differences ΔH agree with P₀/6 within 10⁻⁹ per entry on these numbers, P₀ selecting j=0. The matrix comparison checks the off-diagonals too.

For each spatial setting use the even part cⱼ=Re(mⱼ/m₀). Remove its constant component and divide by its value at the twice-raised placement,

    uⱼ = (cⱼ−mean c)/(1−mean c),       χ = Σ uⱼ ΔHⱼⱼ / 18.

This is the finite cosine component of the excess price per squared-flux increment of 18, normalized to the response of a contact at 0. It cancels any uniform price. The first two entries of u are (1,.355072) and (1,−.866581). Their determinant has magnitude above 1.22. Thus two real contrasts suffice for all three diagonal prices modulo a constant. Equality of the two χ readings forces the prices at 1 and 2 to agree, hence the same χ for every such spatial test with nonzero normalization. This implication is specific to this aperture and the local diagonal comparison.

## A held prediction and controls

Place the pulse after five counts and read after fourteen. Predict the full complex return relative to the unpulsed zero-delay gain and parked phase using only the pilot actions plus the parked excess at 0. The intermediate pitch enters neither inversion nor selection of that price.

| Applied wave number | f=−1 return | f=0 return | χ with changed profile |
| ---: | ---: | ---: | ---: |
| .929403 | −.488661−.131520i | −.492730−.164835i | .01008119 |
| 2.788208 | −.111573+.338430i | −.097397+.227124i | .00725328 |
| 1.858805 | .024990+.106749i | .051254+.167057i | .00934508 |

Nominal forecasts agree within 10⁻⁹. In the separate control add 1/24 radian at j=1 during each double visit at f=−1. All spatial calibrations remain unchanged. The nominal return misses by at least .018, and the two measured contrasts recover the changed profile and predict the third. A wider interaction can therefore imitate a change of strength.

**Resolution.** For absolute rate errors ≤10⁻¹⁰ the single-transfer harmonic magnitudes above .24 give phase error below 10⁻⁹ per t. At fixed chart, k costs at most √3·2·10⁻⁹/.000299 < .000012 and the held phase costs below 7·10⁻⁹ by its linear coefficients. Survey drift needs separate bounds. Each m costs ≤4·10⁻⁹ and F costs ≤1.2·10⁻⁸ in norm. The outgoing harmonic magnitudes lie between .017 and .052. Thus the column error is below 1.5·10⁻⁷ by the [division and inversion check](test_spatial_vertex.py), including parked phase error. With column basis gain above .26 the [polar and logarithm bound](line_vertex.md#resolution-and-scope) gives active action error below .000020. Including the pilot's .000006, contrast absolute sum below 2.72 and normalization denominator above .42 gives χ error below .0000041. These concern computed rates and calibrated pulses.

**2b · Scope.** The measured quantity is the gradient of an applied phase in a specified spatial survey. A free recoil standard or an independent clock and range comparison would be needed to identify physical transferred momentum. The left arm alone is blind to the component normal to its plane. The full calibration uses both right holders as well. No intrinsic running or lightest charged threshold follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.spatial_vertex"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_spatial_vertex"
~~~
