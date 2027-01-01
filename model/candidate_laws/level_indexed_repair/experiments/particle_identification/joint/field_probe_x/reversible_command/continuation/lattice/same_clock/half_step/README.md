# A joint reading tests the clock between two observations

**2a and 2b · Driven level-indexed repair v0.1 on two bounded Level 202 collars.** Observer N (33358336) reads A and B every 14 receipts. Changing how two donors are paired leaves **every single-counter transition unchanged**. Yet the sum of the counters now stays correlated four times as strongly. No common change in the duration of a step explains the split under the [positive transfer assumptions](PROOF.md).

| Reading modulo three | Previous correlation at 14 | New correlation at 14 | New correlation at 28 |
|---|---:|---:|---:|
| A | 7/16 | 7/16 | 49/256 |
| B | 1/16 | 1/16 | 1/256 |
| A+B | 1/16 | 1/4 | 1/16 |
| A−B | 1/16 | 1/4 | 1/16 |

N can score any zero as two and the other answers as minus one, then average the products at the stated lag and divide by two. Choosing either other answer in place of zero gives the same result.

## Which comparison changed?

Keep the [commissioned preparation and reader](../../README.md). Each command uses a chosen donor d once and e twice, six N grants after each of those three, then the same rule for seven correction grants. It still costs 28 buyer payments and 14 N receipts. W, P and Z are 32670721, 33363969 and 33358343. All grants and the enrollment are supplied. The only change to the experiment is the table of choices for d and e.

In the earlier experiment each of sixteen pairs had one ticket. Now use the [forecast table](PLAN.md) with 48 tickets. Every pair remains possible. N, W, P and Z each occur twelve times in each role. For instance NW now has four tickets and NZ one. These are deliberate correlations between the two choices within a command. We count each ordered pair of successive tickets equally at each of the nine starting reports.

In a fresh continuous tour on each collar, **all 729 predicted counts** for triples of joint readings held over **20,736 windows**. The [reader](read.py) first scores the uninterrupted book of N alone. It then matches each issue with its receipt, **1,625,265 payments per mount**, verifies the enrollment and checks each 14-receipt span. The two mounts repeat the same commands. The frequencies are exact on this census.

## How N can tell

The earlier calibration gives the four increments of the pair (A,B) for N,W,P,Z as (0,0), (1,1), (1,−1), (1,0). The double use of e makes its increment negative modulo three. Counting differences of the two chosen increments gives the following predictions per starting report. The counts are **per destination**.

| Change | Independent, out of 16 | Paired, out of 48 |
|---|---:|---:|
| Neither changes | 4 | 16 |
| Only B changes | 3 | 7 |
| Only A changes | 1 | 1 |
| Both change | 1 | 4 |

Multiply the counts for two successive transitions to get the predicted count of each triple. Summing over B or over A returns the same marginal transition probabilities in both experiments. With independent tickets across commands this equality extends to the complete history of either counter on its own. That continuation is a theorem about the enrollment. The exhaustive tour itself checks through two lags.

## What a shorter clock would have to predict

The paired experiment passes stationarity, time reversal and both reflection positivity tests at the 14-receipt cuts. A stationary, reflection-positive extension at seven receipts would assign a transition from (0,0) to (1,0) the frequency **(2−√7)/36**, which is negative. This is an exclusion of that extension. No detector returned a negative number of arrivals. It uses the measured first **and** second lags and permits hidden memory. The [finite argument](PROOF.md) also excludes a reversible equilibrium Markov evolution sampled at independent, identically distributed random durations. A single undamped sinusoid for each contrast would require the wrong second lag.

N actually knows the endpoint answer by receipt seven. Keeping that forecast until receipt fourteen illustrates the failure of stationarity directly. The joint answer changes in 13,824 first halves and zero second halves among the 20,736 windows, taking the first command in each window. No new report is extracted from the second half.

A **classical discrete chain** with correlated funded commands still explains all the results. The independent control also has a [continuous reversible diffusion](../../MODES.md). The two protocols expose different transfers despite identical individual decays. These data cannot establish that logarithms of those decays are physical excitation energies. No global timestamp, equal elapsed time per receipt or source of autonomous frequencies has been established.

[Three variable clocks](PAIRED_GENERATOR.md) reproduce every triple with the same proposed quantum generator. If an intermediate sharp measurement can be suppressed, a comparison after three commands can challenge the entire family.

## Replay

Run `python3 -IBS read.py` here to check the [observer books](books.json.gz), exact square root, independent control and both complete payment histories with Python 3.11 or later. The [acquisition](acquire.py) uses the reference dependencies and C compiler. Run `python3 -IB acquire.py` to repeat both native runs and compare the archive after decompression.
