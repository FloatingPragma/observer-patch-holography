# Which Chime II channel readings require the signed kicks?

**2a · Observer measurements.** The held linear response requires the kick
records. The direct polynomial reader supplies its own ordering correction.
Removing every signed kick leaves all four direct and mixed estimates unchanged.

## Replay and look-ahead check

Home 0 selects one direction in the lowest positive triplet using its first
corner. The observations combine records across the whole sphere. Each trial
starts with a fresh thermal preparation on the same settled load record.
The 20 and 80 homes respectively count 4 and 20 monitor rounds before release.
The archive has a common receipt sequence up to the longest lag. The shorter
lags come from the acquisition loop, without an individual timestamp per trial.

The [control](channel_control.py) checks the load journals and gains, then
reruns the original sampler with seeds 616181 and 616182. All 122,880 archived
triples of early reading, signed kick and late reading replay exactly. Only
the first 256 projected preparation sequences per lag are stored. For the
rest the check depends on seeded regeneration.

An independent regression expresses every preparation report and both release
coordinates as linear combinations of independent Gaussian noises. It solves
the joint covariance equations once, using only preparation reports as inputs.
All stored forecasts agree within `1.0e-14`, including the held halves.
This rules out a numerical need for terminal answers in those forecasts.
The replay cannot establish how the seeds were originally selected.

## Counterfactual on the same records

Let Y and R be the early and late readings after subtracting the forecast,
J the projected sign vector, and H the momentum response computed by powering
the declared step matrix. The held linear reading averages R(Y − iJ/2).
At level 0 after one free round, the held average of RJ is 0.33757 ± 0.00555
(one standard error), against H = 1/3. The [results](channel_control.json)
retain all six comparisons.

Replace J by zero and R by R − HJ, keeping all other records fixed. This
algebraic control removes the signed drive while preserving early probe noise
and recoil. The linear imaginary part becomes zero at every lag. The direct
polynomials use Z = R − HJ and explicitly insert −iH/2 for each cross pairing.
Both inputs to that calculation survive the control unchanged.

An independent derivative recurrence reproduces the four direct polynomial
outputs within `2.2e-14`. With exact marginal widths and centered Gaussian
readings, the expected generating function is exp[(Cov(Y,Z) − iH/2)tu].
Its equal-order derivatives give n! times the nth power of the ordered
contraction. Unequal orders vanish in that ideal calculation. Fitted widths
have finite-sample error and bias. The real mixed 2,4 readings include
−0.141 ± 0.045 at level 0 lag 1 and −1.823 ± 0.654 at level 1 lag 2
(32-group jackknife, before any multiple-comparison adjustment).

The separate group products in [channels.py](channels.py) assume Gaussian
factorization. Neither those products nor the direct ordering correction
independently establishes the ordering rule. Powers of this one global
projection also differ from spatial averages of local field powers.

Run from the repository root with
`python -B -m model.candidate_laws.chime_v2.channel_control`.
