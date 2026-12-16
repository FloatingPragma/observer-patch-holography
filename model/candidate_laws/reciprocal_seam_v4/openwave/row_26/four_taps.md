# Four local reports change where a charged probe lands

**On a prepared five-holder release, the probability that holder 2996 finds the lower back home changes in proportion to the independently measured pulse energy and to inverse distance squared.** The detector counts one event. The displacement used to schedule the source taps is supplied. The experiment establishes a response to those reports and gives a control against attributing it to gravity.

[Calculated rates](four_taps.json) · [Replay](four_taps.py) · [Independent checks](test_four_taps.py) · [Finite implications in Lean](FourTaps.lean) · [Contact coefficient](tap_coefficient.md) · [Equal prices](quiet_price.md) · [What happens without the handoff?](first_push.md)

## 2a · What the observers record

Start with the [paired signed launches](mark_limit.md) on E and D. Use unit load, width 1/80 and N = 960 sweeps per label unit. Two copies share a fair hidden preparation sign σ. At the chosen sweep each guide has counted two continuing writes per sweep since its own release. On each copy choose one of E1542…1543 and one of D1542…1545 independently and uniformly. Report the X signs, reversing the last two D polarities as in the launch comparison. Keep all four reports separate.

Each local sign has zero mean even given σ. A mark on one guide needs a mark on the other, so the unseen companion distinguishes that branch from the blank. For the two reports x,y on a copy, the probability after averaging over tap choices is
\[
 (1+\sigma\mu_j xy)/4,\qquad
 \mu_j=\sqrt{\pi/2}\,c\,h_j/N .
\]
Here \(s_j=1/8+j/N\), h is the centred derivative of the prepared primitive and c is the measured blank probability. The two copies have independent tap choices. Averaging their product distribution over σ gives
\[
 \Pr(z_1,z_2,z_3,z_4\mid j)=(1+q_j z_1z_2z_3z_4)/16,\qquad q_j=\mu_j^2 .
\]
Every group of at most three bits is uniform. No additional shared random mask is needed. [Direct projections](four_taps.py) of the two guides at sweeps 356, 360 and 364 check all sixteen probabilities. Drawing σ independently on the two copies gives the blank response.

### One contact

Use the first five [Level 4 holders](five_sites.py) of the [charged path](../row_23/pair_kick.md). The wiring comes from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. The source team supplies the reports to fresh holders. The preparation, correspondence between teams and angular settings are supplied.

| Path index | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Holder | 2967 | 2964 | 2996 | 2984 | 3028 |
| Input | E first | D first | lower 5 | E second | D second |

Encode + as 1 and − as 2, applying the one preset polarity below to E first. All four positive charges, the starting position of the lower and the zero starting flux on the four links are the same on every trial. The [exterior](four_taps.json) balances them with positive stocks at 1 and 2 and a lower at 3. The replay checks every word including its electric writes.

The holders alternate A = (01,23) and B = (12,34) in priority order. Count four local continuing writes including waits. There are no intermediate readings. At four, 2996 asks only whether it has the lower. For calibration, supply each of the sixteen words separately. The uniform mean B₀ is .118062364255648. The mean weighted by the product of the four signs is \(k=.00781244314949\). This is the [exact transfer coefficient](tap_coefficient.md) of the registered turns. The returned probability is \(B_0+k\beta\) if the mean input product is β and the other correlations vanish. The calibration requires neither source energy nor distance.

The entire position distribution is unchanged through write three on independent copies. At write four it changes by \(k\beta(0,-1,1,0,0)\). This increases the mean path index by \(k\beta\) and the mean oriented flux on link 12 by \(4k\beta\). The change of the second difference across stops 2,3,4 is also \(k\beta\) in links per squared write. These are ensemble readings. No individual trajectory was monitored.

### Two appointment settings

Choose a fixed unit detector axis u. Draw a direction ν with density \(2|u\cdot\nu|\) relative to uniform solid angle. Draw the earlier label \(m_-=15/32\) with probability 17/32 and the later \(m_+=17/32\) otherwise. Reverse the first report according to the product of \(\operatorname{sign}(u\cdot\nu)\) and a polarity + at the earlier label or − at the later one. These choices precede the reports.

The delay instrument assigns the nearest sweep to \(s=m+r\,\nu\cdot e\), for the supplied receiver-to-source separation \(re\). It uses no energy or inverse-square weight. At a given label, the signed angular integral of the four-report product, before the appointment polarity, is
\[
 (u\cdot e)\sum_j q_j\int_{\mu_l}^{\mu_h}\mu\,d\mu
 =\frac{u\cdot e}{Nr^2}\sum_j q_j(s_j-m).
\]
The azimuthal mean of \(u\cdot\nu\) at \(\mu=\nu\cdot e\) is \((u\cdot e)\mu\). The factor two cancels the uniform cosine density 1/2. The bin ends are \((s_j-m\pm1/(2N))/r\). Require complete occupied bins and available stops. For shifts 0 and 6 the furthest edge is at most 49.5/960 from either label.

The two appointment weights cancel the constant moment. With \(E=(\pi/N)\sum s_j h_j^2\), measured separately by [E alone](single_stop.md), the prediction is
\[
 \boxed{\Pr(\text{home at four})-B_0
 = k\beta = k\,\frac{c^2 E}{32 N^2 r^2}\,(u\cdot e).}
\]
The [Lean calculation](FourTaps.lean) checks the bin, mixture, sum and conversion implications. The tap law, complete bins, measured energy and contact calibration enter explicitly. The replay integrates the angular bins of the raw tap rates. The prediction uses independent E records. Both are calculated expectations.

| r | Projection | Shift in sweeps | Measured E | Home probability | Difference from blank |
|---:|---:|---:|---:|---:|---:|
| 1/16 | 1 | 0 | 13.81219 | .118063078888 | +7.14632 × 10⁻⁷ |
| 1/8 | 1 | 0 | 13.81219 | .118062542914 | +1.78658 × 10⁻⁷ |
| 1/8 | −1 | 0 | 13.81219 | .118062185598 | −1.78658 × 10⁻⁷ |
| 1/8 | 0 | 0 | 13.81219 | .118062364256 | 0 |
| 1/8 | 1 | 6 | 13.98485 | .118062545147 | +1.80891 × 10⁻⁷ |

Doubling separation divides the shift by four. Six extra source sweeps give a factor 81/80. At r = 1/32 bin clipping leaves only 40.34% of the extrapolation. Uniform absolute errors below \(2.67\,10^{-7}\) per rate separate near and far on axis. The two far launch times require errors below \(1.11\,10^{-9}\). No such counting precision is claimed. [Keeping direction and appointment](two_dates.md) separates schedules with identical pooled readings.

## 2b · Which part could be gravity?

Three observations distinguish the detector from a free range measurement.

* An independent sign flip on one wire with mean χ multiplies the shift by χ, including zero and reversal. The source, survey positions, starting charges and every proper subset of the four inputs stay fixed. The [alternative preparation](quiet_price.md) can also preserve the entire joint active price distribution through five visits. It exposes a transfer current at the third stop.
* At load ξ the signal varies as \(\xi/(1+\xi b)^2\), where b is the occupied squared norm at unit load. Exchanging odds \(\xi b=1/2\) and 2 leaves **all** four-report probabilities identical. The independently weighted mean \(\xi E/(1+\xi b)\) changes from 31.78002 to 63.56003. The [separate arrival](../row_27/arrival_phase.md) can distinguish these preparations. A blank calibration remains essential. The unit-load E in the formula above is the launch moment.
* [Return bins](flight_baseline.md) restrict the predicted sign given a clock and direction correspondence. At present the apparatus supplies that correspondence. The [disjoint probe](rim_probe.md) remains insensitive without the handoff.

To infer Newtonian acceleration from this experiment, prove that the same observer-calibrated displacement and duration govern a free release with no externally chosen handoff gain. If one path link has physical length bₗ, the duration of one local write is τ, physical separation is Lr and source energy is εE, the inferred coefficient from the on-axis second difference would be \(b_\ell L^2 k c^2/(32 N^2\tau^2\epsilon)\). An independent physical calibration must fix the conversion and explain why changing a receiver cannot change the inferred attraction. The experiment supplies no such identification. OW-26 remains open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.four_taps` from the repository root.
