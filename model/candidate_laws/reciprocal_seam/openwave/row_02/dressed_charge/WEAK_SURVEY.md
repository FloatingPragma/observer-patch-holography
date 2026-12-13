# Can A find the line without selecting its price?

**Yes.** On a survey of all final frequencies A finds an odd angular weak doublet between **3.4121 and 3.4259 neutral exchange units**. The first resolved peak is at the same bin with and without the intermediate reference selection. The two preparations yield different weak records. Without the selection the peak contains more than twice as many quartets as doublets.

[Counter and decoder](weak_survey.py) · [Independent Fourier and time evolution tests](test_weak_survey.py) · [Source and clocks](WEAK_ZERO.md) · [Exact angular bound](WEAK_ANGULAR.md)

## Read every final frequency

Use the [three comparisons](WEAK_ZERO.md#four-observers) at A 1553752664 with Z 1553752996, B 1553752667 and H 1553752688. The opening is 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The booking fixes the ports. The coherent schedule, detector, preparations and counts are simulated on replicas. Hold the same faces and peer exchanges. Use the same three outgoing order flags and both coins. Start from the zero-exchange blank.

One bank has no intermediate selection. The other retains the slow singlet after the first two comparisons. Neither uses a final energy cut or a selection on the sum of all 66 exchanges. For each frequency keep three counters. The first resolves the weak doublet in the odd four-dimensional rotation type. The second keeps the quartet there. The third counts every other angular result. Keep the rejected preparation count separately.

The source leaves a uniform sum over spectator fillings at each triple. Thus the 660 placements of U and two L suffice. Each permutation on the complete words intertwines this uniform sum. The frequency operator uses all thirty ordinary exchange contacts. The three flags commute with it. The simulation computes the Fourier probabilities by diagonalizing the full matrix and summing contributions, including degenerate ones. An independent time evolution tests the sum at two durations. The peak reader receives only the simulated pointer counts and calibrations.

## Exposure and reference

Take $N=262144$ and $m=N/4$. The amplitude of address $j$ in A's clock control is proportional to the coefficient of $z^j$ in $(1+z+\cdots+z^{m-1})^4$. On that branch wait $N-1-j$ increments before all services and $j$ after. Each increment is $1/8$ of a neutral dimer exposure. Compare paths of equal total exposure with identical collar registers and no record of the service time. Apply the Fourier transform with the sign giving positive frequency for positive excess. Use fresh copies at gain one and at half gain. The pre-service blank is stationary.

For a sharp frequency difference $E$ the ideal centre in bins is $b=NE/(16\pi)$. At signed circular distance $d$ from it the bin probability is proportional to
$$
 \left|\frac{\sin(\pi d/4)}{m\sin(\pi d/N)}\right|^8.
$$
This follows by summing the geometric series four times. The normalization factor is at most one by Cauchy-Schwarz on the $N$ amplitudes. A direct transform of the time coefficients checks the expression. Frequencies are unaliased since thirty projectors plus the link price are below the period $16\pi$. A supplies the short exposure range. Independent counters compare zero delay, one neutral dimer frequency and the three services with internal gain zero. Their maxima are bins 0, 5215 and 6519. Calibrate by subtracting the field centre and dividing by the separation of the neutral and zero centres.

## A bound without a supplied peak list

For $|d|\le N/2$ the bin probability is at most $(2/|d|)^8$. For $|d|\le N/8$ one can replace 2 by $4/3$ using $\sin(\pi |d|/N)\ge3|d|/N$. Thus for a single calibration tone a probability above $(2/3)^8$ places its centre within two bins. A tone at zero uses the neighbourhood across the wrap.

Let $n$ be the number of copies passing the preparation flag. For each bin and each window of thirteen consecutive bins use the binary radius
$$
 \epsilon=\sqrt{\log(128 N/0.01)/(2n)}+10^{-7}.
$$
With seed 79044661258016 and $2^{42}$ simulated initial trials per setting the union bound gives at least 99% simultaneous sampling coverage, including the choice of maximum. The allowance includes grouping frequencies within $10^{-12}$, which changes accumulated phases by at most $3.28\times10^{-8}$. The intervals concern ideal settings. They do not bound laboratory clock error.

Scan upward for the first local maximum in the doublet counts exceeding $2n\epsilon$. Take that bin and six on either side. Every line farther than twenty bins from the maximum contributes at most $13(2/14)^8$ of its weight to this window. Subtract this entire bound and $\epsilon$ from the window frequency to lower-bound the weight within twenty bins. If the result is nonpositive the detector cannot localize a line.

| Gain | Intermediate selection | Bin | Doublet counts in window | Quartet counts | Doublet weight at least |
|---|---|---:|---:|---:|---:|
| 1 | None | 24349 | 17,484,686 | 48,088,245 | 0.0002187 |
| 1 | Slow singlet | 24349 | 257,693,355 | 0 | 0.12429 |
| ½ | None | 15434 | 17,492,023 | 48,086,965 | 0.0002188 |
| ½ | Slow singlet | 15434 | 257,680,646 | 0 | 0.12429 |

The unit-gain interval is 3.4121 to 3.4259. At half gain the interval is 1.7039 to 1.7151. Only after localization use the [integer bound](WEAK_ANGULAR.md). In the selected rotation type every price except the lowest is at least $800/233$ at unit gain. Both upper bounds lie below that threshold at the appropriate gain. Thus the doublet counts locate the line at $5-\sqrt{10}/2$. Preparation with uniform spectators distinguishes it from the other copy. In the slow-singlet preparation a single weak spin added to a singlet has no quartet component, independently of frequency.

Copying the exposure address dephases the clock. The largest marked angular doublet count is 19,720 among 74,966,883,367 prepared copies and fails the peak threshold. The successful measurement requires coherent control. It identifies an internal transition. A free dispersion law, charged-lepton family and a physical vacuum remain outside this reading.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_survey"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_survey.py
~~~
