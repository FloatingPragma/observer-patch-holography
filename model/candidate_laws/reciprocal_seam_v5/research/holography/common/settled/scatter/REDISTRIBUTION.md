# The same total action at two measured radii

[Plan](REDISTRIBUTION_PLAN.md) · [Eight-home programs](RADII.md) · [Receiver proof](SPLIT.md) · [Reader](redistribution.py) · [Counts](redistribution.json) · [Tests](test_redistribution.py) · [Independent geometry test](CUTS.md)

**2a · Result.** A local clock comparison distinguishes a transfer between two detector radii even when the total delivered action and mean transport cost stay fixed. The separately predicted entropy slope is **.12665**, the held result **.12647** and the pooled control **−.00012**. The test changes a correlation between a transport program and an occupied report. No change in the number of occupied reports is needed in the probability law.

**2b · Implication.** If this is the regional entropy in the calibrated Einstein comparison, the reconstructed area at fixed proper volume must respond to that correlation. The previous pooled area reader, supplied only with the original rim signal and the same total incidence, is exactly blind to the transfer. It cannot establish that identification. The new contrast is a prediction to take to a spatial instrument.

## Records and comparison

Use the [same registered eight homes](README.md#which-records-are-compared) on v5 Holographic World fork 204, Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot 0. [Manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. All repetitions here are simulated follow-ups, sampled in aggregate from checked transfer probabilities. A written sign or comparison belongs to the recording home. The accumulated counts do not form one history or a shared elapsed time.

Use the [balanced centre and plus routes](RADII.md), each of 54 visits. Compare D and B on the encoded DB and AC differences, with the XZ sum as the blank. The [two complementary exposures](ECHO.md) deliver $2k,2k,0$ in that order. Transport through the measured interval costs $(19,19,5)k$ on either route, after subtracting the common electric term and including those exposures. This equality is for the diagonal preparations used here. Coherent superpositions, preparations, loading the apparatus and reading the result have separate costs.

Use the two routes equally with active probabilities $p_0=1/2+t$ and $p_1=1/2-t$, each split fairly between D and B. Both signs of $t=1/16$ therefore have mean interval action $k$ and mean inclusive action $12k$. Keep each route marked. A positive $t$ assigns more of the active reports to the centre.

1. **Prediction from signs and odd outcomes.** On active copies measure the three signed means at the terminal pairs by separate questions. Both active labels give the same means on these two routes. In the order above their norms are $0$ and $1/\sqrt2$. On independent copies include the blanks and every missed selection. A uniformly chosen pair returns odd with probability $p_i/4$. Let $D_i$ be four times the difference of these frequencies between the plus and minus interventions, divided by $2|t|$. Use a separate measurement of rim contrast $R$, nominally $3/4$. The static prediction in modular units is
$$
 \frac{2k}{\widehat{\Delta s}}\sum_{i=0}^1 \frac12 D_i\,g_R(r_i),
 \qquad g_R(r)=\frac{1-\sqrt{1-R^2}/\sqrt{1-r^2}}{R}.
$$
Use the previously measured [modular step](echo.json). No entropy count enters this forecast.

2. **Calibration from independent written ticks.** Feed a fresh copy of each axis sign into the [paired tally clock](../skytime/README.md), using independent fair transverse checks after transferring a sharp answer to AC. For one axis of mean $u_j$, first-answer disagreement has probability $d_j=(1-u_j^2)/2$. Each clock interval ends on a disagreement or the first return of the difference of two fair tallies. Count a simultaneous trigger as a disagreement. After $m-1$ surviving pairs the conditional probability of return at pair $m$ is $1/(2m)$ by the ratio of consecutive central binomial survival probabilities. Sampling the numbers of disagreements and then ties among survivors is thus an exact stopped simulation. Keep the pair counts, durations and selection misses.

   The probability that a completed interval ends with disagreement is
$$
 d_j\sum_{m\ge0}(1-d_j)^m\binom{2m}{m}4^{-m}=\sqrt{d_j}=\nu_j.
$$
   This also equals the long-run tick rate per admitted pair. Use the former count for a finite binomial error bound. Even on a diagonal the three axis rates give
$$
 \nu_i=\sqrt{\nu_X^2+\nu_Y^2+\nu_Z^2-1}
       =\sqrt{(1-r_i^2)/2}.
$$
   This combines three separate tapes. No single diagonal measurement or common running time is implied. For the rim take the aligned polar rate and an independent estimate of its contrast on the [reference survey](../sky/TANGENT.md). Freeze $b_i=(1-\nu_R/\nu_i)/R$ rounded to the nearest multiple of $2^{-24}$. The measured weights are .451487 and .086314. This choice implements the static comparison. It is supplied apparatus.

3. **Held entropy.** On independent trials undo transport after the two exposures and ask which of the three pairs reports. The inverse returns the three labels perfectly in this calibration. Independently pass the answer with probability $b_i$. On rejection send a fresh reference answer. The public register sees only D, B or blank. The controller retains every selection and failure. The [Lean calculation](Split.lean) gives $P=(x/2,x/2,1-x)$ with $x=1/2+(b_0-b_1)t/2$. Thus
$$
 S=H_{\rm binary}(x)+x\ln2,\qquad
 \frac{S(t)-S(-t)}{2t}=S'(0)=(\ln2)(b_0-b_1)/2 .
$$
   The equality for a finite difference is exact because the binary entropy is symmetric. The ideal value is $(\ln2)(\sqrt{14}-\sqrt7)/6=.12660403\ldots$. A common retention probability gives zero. In stratified finite batches the spread of pooled counts can depend on $|t|$, but their entire distribution is unchanged by reversing $t$.

## Readings and uncertainty

| Slope in nats per unit $t$ | Estimate | Count bounds |
|---|---:|---:|
| Angular and odd forecast, including the earlier modular-step bound | .126649 | [.12139, .13195] |
| Three reports after the measured clock calibration | .126472 | [.11714, .13580] |
| Same mean retention on both routes | −.000119 | [−.00945, .00921] |

There are $2^{27}$ offers per price or report stratum, $2^{27}$ successful signs per angular bank and $2^{27}$ renewals per clock. Stock and encoding retries precede enrollment. The receipt retains their costs separately for the eight-home apparatus, including fresh replacement reports. The six-home rim references use admission $1/2$ and count misses on their own banks.

Use $e=.00029$ on each measured proportion. For up to 64 proportions the simultaneous Hoeffding failure bound is $128\exp(-2\cdot2^{27}e^2)<2.1\cdot10^{-8}$. Include the separate $10^{-6}$ exception for the previous modular step. The forecast expands signed means by $2e$ and incidence differences by $8e$. The weight increases with rim contrast and decreases with cell radius on this range. The entropy interval is conditional on the tickets actually used. On the measured probability range enlarged by $e$, $|1+\ln P_j|<.67$, giving width $3(.67)e/|t|$. For comparison with the ideal clock the simultaneous calibration intervals for the two weights are [.44950,.45347] and [.08267,.08995]. Rounding adds at most $2^{-25}$ per weight. These bounds address sampling. The physical meaning of time, spatial support and apparatus work is an additional question.

## What an independent measurement must decide

At the [previous receiver](../sky/TANGENT.md) with a fixed incident rim, the pooled probabilities of blank, A and C are exactly $(8,7,1)/16$ for either assignment. The entire 19-outcome vector is unchanged. Its exterior capacity remains $75/32$ bits and $A/(4\pi L^2)=9/32$. These statements follow by exact rational arithmetic on the original inputs. This control holds the original incident data fixed. It does not test a freely responding rim.

If the new entropy is the physical entropy in that same area calibration, stationarity would require
$$
 \left.\partial_t\frac{A}{4\pi L^2}\right|_V
 =-\frac{\sqrt{14}-\sqrt7}{6}=-.182651\ldots .
$$
This prediction uses $\eta\,4\pi L^2=\ln2$. It concerns a redistribution at equal total action and equal volume. A reader confined to the pooled signal cannot supply it. In particular, the measured positive entropy slope cannot be combined with the **unchanged** area of the control to claim stationarity. A physical check must identify which cells those programs sample and how the same observers measure a responding rim or radial intervals. [Two fixed-areal station intervals](CUTS.md) give an independent geometric prediction under the two-shell support hypothesis. The detector centre needs a shrinking-core limit for a point source. The two strictly positive radii in that comparison avoid it.

## Replay

From RER use
~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled
.venv/bin/python -B -Werror -m "$m.scatter.radii"
.venv/bin/python -B -Werror -m "$m.scatter.redistribution"
.venv/bin/python -B -Werror -m "$m.scopes.verify"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/scatter
~~~
