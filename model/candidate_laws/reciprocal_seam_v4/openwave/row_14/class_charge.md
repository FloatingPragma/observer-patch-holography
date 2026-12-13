# Two electric cuts distinguish the two launches

**A fixed six-holder interval preserves a measurable difference between the initially neutral and positive nines.** Use every attempt. At each full sweep from count 52 through 76 the mean charge is below .15 e after an N launch and above .15 e after a P launch. The same threshold fails at 48 and 80. An individual report can come from either class.

[Calculation](class_charge.py) · [Means and probes](class_charge.json) · [Integer bounds and cuts](test_class_charge.py) · [Four-address table](../row_13/identity.md) · [Radial profile](centre.md)

## A comparison with no companion selection

Use the [signed ten on twelve holders](../row_13/escape.md#one-launch-and-one-release), release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive fixes the contacts and priorities. The trials are simulated follow-ups with a supplied preparation, parked faces and a moving tenth member. The two classes have exactly the same total composition. Within each class allow every complex superposition or mixture of the three minority positions.

Count continuing records from release on each holder, including waits. Four aligned counts make one sweep. On a fresh copy at the chosen stop, compare the signed outward electric readings on the two cuts

* 1557806147 → 1557806144, just before path index 3.
* 1557806848 → 1557806851, just after path index 8.

In the declared units subtract the first from the second and divide by three. This gives Q/e over sites 3 through 8 inclusive by summing the charge constraints. The test checks this on every word. No colour, companion, centre, vacancy flag or coherent detector is needed.

| Count | Largest mean Q/e after N | Smallest mean Q/e after P |
|---:|---:|---:|
| 48 | .14137 | .14723 |
| 52 | .14685 | .15560 |
| 56 | .14439 | .15924 |
| 60 | .14136 | .15718 |
| 64 | .13596 | .16079 |
| 68 | .13319 | .15856 |
| 72 | .13649 | .15726 |
| 76 | .13686 | .15072 |
| 80 | .13439 | .14657 |

The numbers are rounded. The comparison was found by examining several apertures and waits. The last four rows test the duration of the distinction. The thresholds and window are exploratory. At counts 68 and 72 the earlier [four-address rule](../row_13/identity.md) had already lost its guaranteed advantage. That failure was specific to a detector.

For the six stops 52 through 72 an absolute error of .003 e in the final mean including calibration leaves both classes on their respective sides. Including 76 requires a tighter budget, for example .0006 e. These are precision requirements. The claim concerns means of identically classified preparations, even if the unknown minority amplitudes or the stop vary within the tested range.

**One trial.** The difference of the two cuts can give any integer from −6 to 6 before division. At both 52 and 64 every such outcome has predicted probability above .000346 on either class for every minority input, by independent sums of the sharp word probabilities. No single outcome certifies the launch. A randomized guess P with probability 1/2 + .23(Q/e − .15) is legal over [−2,2] and succeeds with probability above .50072 on either class through the six stops ending at 72. This is a small one-copy advantage. It uses no optimized address table.

## When the split monitor is hidden

The [two schedules](../row_13/intact.md) admit a sharper comparison on the eight complete sweeps from count 48 through 76. In the unmonitored release let W = 1. With the monitor let W indicate survival, scoring earlier stops as zero. Write q = W Q/e. The [exact checks on the rounded records](test_schedule.py) give

* Mean q − .147 W below −.00015 for N and above .00015 for P on free copies.
* Mean q − .1494 W below −.00015 for N and above .00015 for P on monitored copies.

Use the threshold for the recorded schedule. The bounds come from leading minors of both three-column blocks and are retrospective. Even 10⁻⁵ error per input score mean (including rounding and threshold calibration) leaves both signs distinguishable by the row-sum estimate below.

If the experimenter may mix the two schedules and the ages while withholding both, even knowing the two means of q and W exactly can fail. Normalize each of the following vectors in the minority basis A,B,C. At 52 use N with (4, −7+i, 6) and the monitor. Compare a mixture of three P trials with (5, 1, 0) monitored at 76, (6, 6+5i, i) free at 48 and (1, 0, 0) free at 48. Use the three P columns (1, 1−⟨W⟩, ⟨q⟩) to solve for weights reproducing the N column. Rational elimination gives all weights above .001 and sum one on the rounded [free](class_charge.json) and [monitored](../row_13/intact.json) readings. This is an ambiguity of these two means. The full histograms may differ. A [joint electric and colour comparison](compact_readout.md) at the same two cuts distinguishes the classes even across the unknown schedules and stops.

## Use exactly the trials of the neutral profile

There is a second way to retain class information. On the [profile preparation](centre.md) let A = 1 if the last occupied site is a neutral upper, 0 otherwise. On a pass omit that upper and find the unweighted mean position of the nine remaining sites. Let qᵣ be the enclosed charge in units of e within r links of the mean, zero on a miss. This aperture moves with the recorded positions. No label follows the original companion through exchanges.

| Test | N | P |
|---|---:|---:|
| Mean q₃ given a pass at 52 | .11171 to .18184 | .19996 to .36339 |
| Mean q₃ given a pass at 64 | .12114 to .17865 | .18974 to .35480 |
| Mean q₄ given a pass at 52 | .10199 to .16403 | .16780 to .30210 |
| Mean q₄ given a pass at 64 | .10137 to .14839 | .17187 to .29027 |

A .185 threshold on the first two rows works at both profile stops but loses separation at 56. **The fourth aperture gives a longer test.** On every full sweep from 48 to 76 the all-attempt mean of 6q₄ − A is below −.003 for N and above .0012 for P. Equivalently the conditional charge means lie on opposite sides of one sixth e. Both classes pass more than 17% of the time. The same threshold fails for some P inputs at 44 and 80. An error below .001 in the all-attempt score would preserve the sign.

The old four-address detector is a useful adverse control. At both profile stops it guesses N more than half the time **in both classes** after conditioning on A. Its unfiltered guarantee cannot be transferred to a selected sample. In particular an upper selected after P cannot be the original lower companion. The fixed-cut and profile comparisons test information about the launch. Neither proves that an identified body stayed together or that a particular profile belongs to a free neutron.

Even knowing the two scores together cannot certify a launch in one attempt. The fixed charge difference and the moving score 6q₄ − A have 67 attainable joint outcomes. Direct propagation gives each outcome probability above .000028 on every input in either class at every complete sweep from 48 through 76. This check concerns those two numbers. A detector retaining additional information is a different test.

## How to check every amplitude

The receipt includes the [36 probe means](../row_13/reader.md#the-comparison) in units of 10⁻¹⁰. Reconstruct each Hermitian comparison by subtracting the mean of the two sharp results from the equal superposition result, with the imaginary sign reversed for the quarter turn. Restrict to the three columns of each class. For a bound on an unconditional mean use the leading principal minors after subtracting the threshold with the right sign. For a conditional mean replace the identity multiplying the threshold by the pass effect. The tests certify the common bounds by integer arithmetic and compare the two original profile stops against the separate charge calculation.

With an error ε per probe mean including rounding, each three-column block has operator error at most (1+4√2)ε by row sums. For the score use the directly recorded score bank or include both charge and pass errors. The integer certificate is for the rounded predictions. It does not certify an achieved laboratory precision.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.class_charge" --mounted
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_class_charge"
~~~

Omit `--mounted` for the deposited chart.
