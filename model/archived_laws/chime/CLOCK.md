# A clock and a ruler made from gateway reports

**2a · Sign readings.** Observers 0 through 19 on each sphere retain their last three signed [gateway reports](memory.py), in units of the meter noise. Each prepares fresh copies of its neutral [monitor](PORTS.md) using these fixed reports. The clock counts couples of sign readings. The sphere's comparison count, the field's meter count and the clock's ticks are separate.

**2b · Conditional geometry.** The [static patch theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1691) applies if we call the distinguishability of nearby preparations proper length and take this clock as a resting clock. These choices yield a de Sitter metric on the sampled region of preparation space. The test leaves open whether physical locations and clocks have these readings. [Independent gateway echoes](SKY.md) fail the corresponding static light test.

## Preparation and prediction

The [instrument](clock.py) chooses one of three gateway slots uniformly. The slot names port 0, 1 or 8 respectively. Its normalized reading g sets a Ramsey angle in radians. A positive click prepares that port's doublet ray. A negative click prepares its opposite. The code sums over these choices before sampling. No radius or clock rate enters. The three noncoplanar axes give a three-dimensional region inside the ball. The periodic response leaves different gate reports indistinguishable. The monitor is always present, so q = 1.

Each observer asks the three Cartesian sign questions on separate copies, 262,144 trials per axis. The doublet turns come from the native port drive. Twice each plus frequency minus one estimates one component of u. A question along n has plus probability (1 + n·u)/2. Maximizing the Fisher information of this binary answer over n gives the [ruler](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1608) (I − uuᵀ)⁻¹ in squared units of the chosen length scale. This is calculated from tomography.

* On fresh copies ask along the measured radius. Each couple contains two answers and two independent fair bits. Accumulate each bit in its own tally. Write one tick and clear both tallies whenever the answers differ or the tallies coincide. Compare 65,536 couples with a separate unpolarized calibration at observer 0. The [renewal argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1640) predicts a relative rate f = √(1 − |u|²). Counting only different answers on the same word predicts f².
* Pair observers (0,1), (2,3) through (18,19). Predict D by cosh D = (1 − u·v)/(fᵤ fᵥ). Freeze the two directions maximizing and minimizing (1 + n·u)/(1 + n·v) on tomography. At each extreme λ the vector u − λv has length |λ − 1|. On independent copies count 262,144 answers per endpoint and direction. Measure half the difference of the two log frequency ratios. This comparison uses no transit times.

## Errors on the held readings

Root mean square errors are in central rate units for clocks and dimensionless units for D. Sphere seeds are 1801 + level and meter seeds 200 + level.

| Level | Tally vs f | Different only vs f | Different only vs f² | Likelihood vs D |
| --- | ---: | ---: | ---: | ---: |
| 0 | 0.00429 | 0.09082 | 0.00280 | 0.00464 |
| 1 | 0.00303 | 0.10289 | 0.00379 | 0.00339 |
| 2 | 0.00348 | 0.08680 | 0.00568 | 0.00348 |
| 3 | 0.00306 | 0.10221 | 0.00367 | 0.00583 |

The replay propagates first-order sampling errors from tomography, held frequencies and the common centre. For tick rate b per couple the long-run variance of its estimate over N couples is (1 − b)/N from the first two renewal moments. Each reported standard error is marginal. Two of 40 likelihood differences exceed three estimated standard errors. At level 0 observers 0 and 1 read 0.42890 against 0.41605 (3.46). At level 3 observers 10 and 11 read 0.35299 against 0.34047 (3.41). Directly computing u as the average of the three port axes weighted by sin g gives conditional expectations at the frozen directions of 0.42525 and 0.34863. This check uses the preparation and leaves both discrepancies in the results.

## Replay

Call `clock.audit(log, memory.reports_at_gates(log, tape))` for the simulated copies. Pipe its raw JSON member to `.venv/bin/python -m model.candidate_laws.chime.clock` from the repository root. The decoder uses just the sign counts and clock words. The base64 payload lists observers in order followed by the centre. Each couple occupies four bits, most significant first, two answers then two tally bits. Likelihood counts are ordered by pair, endpoint and then maximum before minimum.
