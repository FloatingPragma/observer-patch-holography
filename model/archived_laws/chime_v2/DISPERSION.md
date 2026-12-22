# 2a · How fast a local impulse rings

Home 0 launches from each of its three corners. Each corner on the sphere measures position repeatedly. The observer compares opposite launches after receiving the readings. Two early counts at the first source give a frequency and amplitude. The test asks whether those numbers predict later readings from the other two sources.

## Preparation and apparatus

[Acquisition and reader](dispersion.py) use the fully settled [load histories](../chime/SPHERE.md), levels 0 through 3 with seeds 1801 through 1804. The field preparations are fresh. The independent thermal memories have mean occupation one and variance 1.5 in each quadrature. Apply the final load gains, the three local strokes, gain 1/3 and the level dependent monitoring schedule of [Chime](../chime/SPEC.md). For this comparison marginalize the preparation pointers. Their backaction stays in the sampler. No particular preparation report is selected.

For each source use eight independent pairs of trials. A trial reads all positions once, then delivers a momentum kick of +4096 or −4096 action-normalized units at that source. An independent fourth set repeats the first location with release phases disabled. The large amplitude reduces the effects of the noisy preparation and probe recoil. This apparatus assumes unlimited oscillator range. The launch is external.

Let d = 2ᴸ. Home 0 marks its acknowledged count at launch. Each home counts another 4d completed rounds, at most the preparation length. At every count including zero, a position probe adds independent noise of variance 1/2 and kicks the conjugate momentum with variance 1/2. The acquisition uses the three strokes on the graph. It takes no positions in an external chart, angular frequencies or spectrum as input. The [records](wave/) keep the single-precision position reports for every source, sign, trial, count and corner. One count table suffices because the fixed acknowledgement protocol is identical across the batch. The shared corner labels and complete collection of reports are supplied. The comparison places no bound on the delay of that collection.

## Inference from the reports

Divide each positive-minus-negative trace by 8192. Zero-mean recoil changes the variance. Linearity and independent preparations leave the mean signed response unchanged. This identity concerns the driven mean. Repeated probing alters the fluctuation covariance.

The reader builds K from the known incidences and corner weights as in [the field derivation](../chime/FIELD.md). The two detectors average over the first three and next five positive eigenvectors respectively. With P the corresponding projector and j the launch corner, apply row Pⱼ divided by Pⱼⱼ to the signed traces. This normalizes a unit source at j. These averages extend over the sphere. The three source placements sample different spatial weights within each band. They give no general measure of rotational symmetry.

For mean trace y use θ = arccos[y(2d)/(2y(d))]/d, assuming 0 < dθ < π. Predict y(d) sin(tθ)/sin(dθ) at every count t from 2d+1 to 4d on the other sources. The branch and sine model are hypotheses. The reader also estimates each source frequency independently. Errors use deletion of one complete trial pair at a time, keeping the correlations between counts.

## What the test resolves

Use the same phase gain h = 1/3 at every level. For eigenvalue k the two half kicks and drift predict θ = 2 arcsin(h√k/2) and signed response h sin(tθ)/sin θ. The long-wave approximation predicts sin(th√k)/√k. Both predictions use the settings without a fit. The frequency unit is radians per acknowledged release round. If the initial triangular edge is one length unit, subdivision gives 2⁻ᴸ and the long-wave convention gives h√(3/2) 2⁻ᴸ time units per count. This is a coordinate convention. No independent clock calibration enters.

The frequency column uses the first launch. The last four columns give root mean squares across the held counts and both other launches. The empirical error uses the two fitted readings.

| Level | Band rank | Frequency ± standard error | Gate frequency | Reading | Empirical error | Gate error | Long-wave error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 3 | 0.61640 ± 0.00066 | 0.61679 | 0.4670 | 0.00079 | 0.00012 | 0.01549 |
| 0 | 5 | 0.92669 ± 0.00032 | 0.92730 | 0.1892 | 0.00066 | 0.00022 | 0.04865 |
| 1 | 3 | 0.33770 ± 0.00025 | 0.33830 | 0.7867 | 0.00315 | 0.00025 | 0.00834 |
| 1 | 5 | 0.56458 ± 0.00012 | 0.56436 | 0.3993 | 0.00076 | 0.00027 | 0.03085 |
| 2 | 3 | 0.17268 ± 0.00028 | 0.17271 | 1.5483 | 0.00168 | 0.00108 | 0.00486 |
| 2 | 5 | 0.29601 ± 0.00009 | 0.29607 | 0.7529 | 0.00119 | 0.00103 | 0.01523 |
| 3 | 3 | 0.08696 ± 0.00017 | 0.08677 | 3.1303 | 0.02513 | 0.01135 | 0.01299 |
| 3 | 5 | 0.14981 ± 0.00009 | 0.14973 | 1.4639 | 0.00440 | 0.00284 | 0.00723 |

With release muted the largest late root mean square is 0.00399. Before launch the largest is 0.00330. One of the 24 frequency estimates lies more than three estimated standard errors from the gate prediction. The third launch at level 2 in the first band gives 0.173192 ± 0.000143 against 0.172713. These uncertainties use only eight independent pairs. At level 3 the first band's estimated noise on the held mean is 0.00883 root mean square, so the two predictive errors there do not clearly distinguish the dispersion formulas.

The detector resolves a driven response. A noisy classical linear circuit gives the same response. This test leaves the quantum interpretation and the maximum randomness of the full preparation to independent evidence.

Run `python -m model.candidate_laws.chime_v2.dispersion` from the repository root to regenerate the four archives with seeds 87276 through 87279. Call `audit(log)` with the corresponding settled home receipt to read the archive and reproduce the comparisons.
