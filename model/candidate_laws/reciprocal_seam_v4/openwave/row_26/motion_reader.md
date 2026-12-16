# Five visits turn the phase into a position report

**A lower released at 2996 can read both quadratures of a supplied two-site signal.** The five possible destinations at visit five recover both populations and the complex coherence. Even pooling all four earlier position distributions on fresh copies loses a direction. With repeated coherent transfers from the E guide, the same instrument recovers all three moments of the signed pulse.

[Position rates](motion_reader.json) · [Replay](motion_reader.py) · [Interval calculation and controls](test_motion_reader.py) · [Five-site wiring](five_sites.py) · [Four-tap comparison](four_taps.md)

## 2a · Count a different label from the signal

Use the first five holders of the [Level 4 path](../row_23/pair_kick.md) in order 2967, 2964, 2996, 2984, 3028. The release is `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups with fresh stocks. Number the positions 0…4. The priorities in path order are 19,23,22,31. Alternate A=(01,23) and B=(12,34) from A. Each participant counts matched continuing writes from release, including waits. The lower starts at 2. The other four start with colour 1, except for an optional colour 2 at 0 or 3. All four internal fields start at zero. The held exterior balances them, with colours at holders 1 and 2 and another lower at holder 3.

At one chosen count record **only the position of the released lower**, retaining all outcomes. Write b for the five blank rates without colour 2 and I,J for the two sharp launches with colour 2. Also calibrate on the two equal superpositions with second amplitude relative to first +1 and −i, giving rates R and Y. At each count use
\[
 G=(I-b,\ J-b,\ 2R-I-J,\ 2Y-I-J).
\]
For an unnormalized positive block ρ on the two input positions with trace at most one, put
\[
 x=(\rho_{00},\rho_{33},\Re\rho_{03},\Im\rho_{03})^T .
\]
The five rates are \(b+Gx\). Indeed the two-colour component evolves linearly and the lower detector has no cross term between different colour counts. The unused probability gives blank. The sign of the last column follows from \(\rho_{03}=i/2\) for the −i calibration. No access to an unobserved companion is required.

The first four rows at count five have determinant between −1.37154 and −1.37153 times \(10^{-5}\). Solve for x once, then predict counts six and seven by their separate calibrations. The [128-bit interval test](test_motion_reader.py) builds independent 5- and 20-word matrices. With the lower at j the electric price is \(16|j-2|/108\), since each crossed cut carries ±4. Add \((\pi/4)(I-S)\) on each active edge, exponentiate with sign −i, and sum probabilities over the unobserved words.

**Why five is sharp here.** For a specified path of the lower, each stay or transfer has a scalar amplitude independent of the other colours, times a unitary relocation or rotation of those colours. Each reachable destination has just one path for the first two counts. At count three only 2 and 3 can have multiple paths, so their contrasts against blank sum to zero. At count four site 0 waits and the response at 1 plus 2 equals the earlier response at 2. Thus even the pooled rank is at most three. The interval test certifies ranks one and three at counts three and four by nonzero minors. Any missing linear direction gives two physical alternatives by perturbing a positive definite block with trace below one both ways. The claim concerns this handoff, release and single-stop position detector on unrestricted blocks.

## Measure a pulse by motion

Use the [real signed preparation and weights](single_stop.md) at N=960. At sweep 360 or 408, for each pair of E sites \(i<j\) at separation at most four, supply coherent transfer of their two colours to 0 and 3 on a fresh instrument. This can be specified by swapping each selected colour with the corresponding fresh 1, with the same relative phase as calibration. Replacing the transfers by operations that retain a separate record of the transmitting site would dephase the input. The transfer, phase convention and independent path copies are supplied. There is no claim of an autonomous link between these guides.

There are 1,606 choices on 404 E sites. D is never read. For the [launch](mark_limit.md) at unit strength with joint occupied amplitude matrix X, the predicted two-position block is the corresponding submatrix of \(pXX^\dagger\) with \(p=1/(1+\|X\|_F^2)\). The replay propagates the two transferred amplitudes for each spectator column directly, adds the blank contribution, and decodes from position rates alone. Recover p as one minus the sum of the decoded diagonal entries, using each site's right neighbour except at the last site. For each matrix K,T,V of the single-stop test add its diagonal terms once, and for every i,j add
\[
 2\Re H_{ij}\Re\rho_{ij}+2\Im H_{ij}\Im\rho_{ij}.
\]
Divide by the recovered p and use the [clock weights](single_stop.md) to get M,E,P. No source shape enters the decoder.

| Launch | M | E | P |
|---|---:|---:|---:|
| Centre | 27.62439 | 13.81219 | 6.90722 |
| Balanced early and late | 27.62439 | 13.81219 | 6.93419 |
| Overlapping, + | 46.56478 | 23.39014 | 11.75166 |
| Overlapping, − | 39.76143 | 19.96720 | 10.02883 |

All seven launches agree at both appointments with the independent two-pair sign scan to within \(10^{-8}\). Every held position probability agrees within \(10^{-10}\). At the centre, sweep 360, E indices 200 and 201, the probability at 3028 on write five falls from .698337 to .695783 when independently changing the transferred relative sign with probability one half. This control preserves both transmitted populations.

**Precision.** For exact calibration and absolute error ε per rate, each decoded component costs less than 46ε. Summing the absolute coefficients over all settings bounds errors on p and on the three numerators p(M,E,P) by \((18261,5.63\cdot10^7,3.1\cdot10^7,1.76\cdot10^7)\epsilon\) at either appointment. For a moment of magnitude Q and numerator bound Bε, use \((B+18261Q)\epsilon/(p-18261\epsilon)\) when the denominator is positive. Calibration and transfer errors are additional. These are calculated predictions with a high precision cost. The motion identifies the source under the stated pulse calibration. It measures no change in an exterior clock, area or gravitational attraction.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.motion_reader"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_motion_reader"
~~~
