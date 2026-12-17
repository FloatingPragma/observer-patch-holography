# What one accepted report does to the receiving bank

**Result.** The receiving bank transmits the sign and the angular pattern. With one exposure per accepted report the central angular log-length derivative is **.02377 ± .00071** versus **.02381** predicted. An independent action comparison gives **.02431 ± .00793** in the same units. The uncorrected sum of later visits predicts .01048 and the previously normalized sum predicts .07074. The one-exposure response has its own coefficient. There is no free fit of that coefficient once this instrument is chosen.

[Deposit plan](FILTER_PLAN.md) · [Reader](filtered.py) · [Deposit counts](filtered.json) · [Angular follow-up plan](LOCAL_PLAN.md) · [Reader](local.py) · [Angular counts](local.json) · [Tests](test_filtered.py) · [Lean](Local.lean) · [Entropy test](LOCAL_ENTROPY.md)

## 2a · A positive receiver with a hidden input setting

Use [the same Level 202 v5 registration](README.md#2a--who-compares-what), job `20261216-v5-r13952-02`, shot 0, fork 204. Manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. These trials are simulated follow-ups. The source is **fixed at rest**. The eleven words here select the receiver's comparison. This differs from the [earlier experiment](README.md) in which they transform the source.

Choose the hidden pilot $v$ with the registered stationary weights. Produce its D/B or blank signal by the paired intervention. Prepare two **additional** matching pilot copies, independent of the signal conditional on $v$. The receiver can apply the following operations without knowing the address.

1. Realize a signed permutation of a pilot's axes by quarter turns on its high bit. Only proper rotations are necessary. Each representative has a repeated coordinate in absolute value, so an improper transformation can be composed with a reflection fixing that representative. [The high-bit rotation check](blind_gate.py) gives the whole group.
2. Independently on each copy use [random extraction](../scatter/path.py). Choose one low bit fairly and require all six positions outside its two selected rails to be vacant. Route onto A,C. For any subsequent effect $E$ the original effect on the odd code is $(E\otimes I)/4$. The reader verifies each extracted effect. No successful extraction is treated as costless.

3. Apply the same [four-rail word](../skyboost/filters.py) to both copies. The reader checks the eight-site implementation, including the common electric phase relative to the six-site transfer. Keep only double success, counting every rejected proposal. Write $x=w/\gamma$, $s_x=\sqrt{1-|x|^2}$ and $d$ for the receiver filter's gain. The one-copy probability is $P=d\gamma(1+x\cdot v)/4$. The unconditioned sign vector $b'$ satisfies
$$
 P^2-|b'|^2=d^2(1-|v|^2)/16 .
$$
4. Choose fairly among seven tickets. On one ticket accept double success. On two tickets per axis also require opposite signs along that axis. This constructive rule uses independent terminal records. It needs no simultaneous two-copy operator.

Thus the probability of admission is
$$
 \frac{4P^2-|b'|^2}{7}=\frac{(d\gamma)^2}{32}
  \frac27\left[3(1+x\cdot v)^2+(1-|x|^2)(1-|v|^2)\right].
$$
The bracket including $2/7$ integrates to one. Every accepted report therefore samples the **exact order-three transition** at that $x$. The supplier of fresh matched pilots, stationary frequencies, extraction, ticket rule and counters are controlled parts of the apparatus. [A different two-answer device](BLIND_GATE.md) realizes this transition on the 57 internal settings using additional analyzers. Both devices need a known receiver.

## What action is actually delivered

Given the intervention $t=\pm1/4$, the source active fraction at $v$ is $1/2+t F(v)/9$, with $F=|u|^2/6-(u\cdot v)^2$. This slope is obtained from the joint label probabilities before computing the spatial prediction. Conditional on acceptance at $x$,
$$
 p=\frac12+\frac t9 (QF)(x)=\frac12+\frac t9\rho F(x),\qquad \rho=1/28 .
$$
Use derivative with respect to $t/9$ throughout. The [exact generator checks](test_filtered.py) include all eleven choices of source word crossed with all eleven receiver settings, on both preparations. A nontrivial source gain multiplies the slope by its own squared gain before correction. Only the rest source is used for the following count experiment.

Deliver the accepted label by the fixed 54-visit centre code and the complementary exposures. Read the [local odd, even and absent outcomes](../skywalk/GAIN.md) on one bank. Their probabilities per **accepted offer** are $(p/2,(1-p)/2,1/2)$. The generator charges $2k$ for odd and zero for the other answers, $k=\pi/4$. Hence the local action derivative is $k\rho F$. Reversing XY changes the sign of the action without changing filter gain or the expected admission cost.

| Receiver $x$ | Observed | Direct exposure | Needed for the raw sum | Needed after correction |
|---|---:|---:|---:|---:|
| Centre | .004772 | .004675 | .002058 | .013889 |
| $(4,4,0)/9$ | −.006174 | −.006185 | −.002722 | −.018374 |
| $(4,-4,0)/9$ | .004429 | .004453 | .001960 | .013230 |

The two right columns are $\rho F/[3(1-\rho)]$ and $F/12$. They follow from summing later visits and using the independently measured angular susceptibility per radian. The first counts use **one report**, with no sum. The result rules out assigning either price to this immediate exposure. It leaves a different payment protocol possible. Even conditional on acceptance, the report costs real rejected proposals. There are 32 proposals per accepted report in expectation at the centre. The work of rejection is absent from the particular generator being priced.

For each intervention take $n=2^{33}$ accepted offers. Draw the failures with the negative binomial law and the accepted outcomes with the multinomial law. If $O_\pm$ count odd outcomes the estimate is $36k(O_+-O_-)/n$. By Hoeffding its sampling half-width is $36k\sqrt{26/n}<.001556$. All 44 tests meet the bound, including the zero predictions on the mixture, on independent reassignment of the input to the two pilots and on a premature sharp position read. The latter changes the bank effects to constant $(1/4,1/4,1/2)$, as verified independently from the generator. Controls and main counts are [saved together](filtered.json).

## 2b · The spatial response of that same rule

Use new repetitions. At the receiving bank, add one for odd, subtract one for even, count absence with zero increment, and open if the tally reaches $+4$ before $-4$. Reset at the first exit. The [stopping proof](../skywalk/GAIN.md) gives $q_4=p^4/(p^4+(1-p)^4)$ and a minimum cost of 32 accepted offers on average at the fair reference within its specified class. This is **per polar decision**, in addition to the admission cost. On $2^{23}$ separate positive-intervention centre decisions, a replay of the ordered steps needed 32.004 offers on average and the longest took 426. The measured mean and the full distribution of waiting times refer to local decisions, with no universal timestep.

Thin the decision by the independent [AC renewal rate](../skytime/README.md) relative to centre, answering fairly otherwise. The new opening probability is $q=1/2+s_x(q_4-1/2)$ in the ideal calibration. The relative clock readings at the two nonzero radii were .800048 and .777844. Use a transverse comparison with signed displacement $y$. Its three probabilities are $q(1\pm y)/2$ and $1-q$. At zero displacement the Fisher coefficient is $q$. On that calibrated statistical ruler, the infinitesimal log-length response is therefore
$$
 h_{\rm one}=\partial_{t/9}\log\sqrt q
   =4s_x\rho F(x)=s_x F(x)/7 .
$$
The angular trial checks the conditional sign gain using both $y=\pm1/8$ and reads admission from the blanks. The [counts](local.json) use $2^{34}$ completed surveys per offset and intervention, by the exact exit probabilities of a seven-state chain. A separate step-by-step replay checks those probabilities. Counts are aggregate simulated draws.

| Receiver | Observed log-length slope | Predicted | First present instead of exit at four | Corrected visit ruler |
|---|---:|---:|---:|---:|
| Centre | .023771 | .023810 | .005975 | .070736 |
| Positive XY | −.024486 | −.024499 | −.006141 | −.072785 |
| Reversed XY | .017636 | .017641 | .004322 | .052408 |

The finite estimate is $9\log(\hat q_+/\hat q_-)$. With $N=2^{34}$ per offset, perturb each pooled proportion by $\sqrt{26/(4N)}$ in the adverse direction. The resulting intervals have half-width below .00071 conditional on the recorded clock calibration. Each conditional sign proportion is checked with the corresponding Hoeffding bound on its admitted count. For direct comparisons the 44 action, 66 admission, 132 conditional sign and three renewal proportions together have sampling exception at most $490e^{-26}$, counting each action difference as a single bounded sum. The independent clocks have $2^{27}$ renewals per rate. Before taking the ratio perturb each by $\sqrt{26/(2\cdot2^{27})}$. For the two noncentral clocks this changes a predicted slope by less than .00003. The finite intervention changes the predicted derivative by less than $10^{-8}$ with clocks fixed on these eleven settings, by substituting $q_4$ in the finite log ratio. These bounds exclude model and calibration choice.

## Gravitational interpretation

The [longitudinal comparison](RANGE.md) now checks the statistical ruler at radius 3/4. The [metric family](COMPLETION.md) shows what changes if the physically matched radial response differs from that statistical reading.

The registered harmonic has spherical Laplacian eigenvalue $-15$ after multiplication by $s$. The [geometric identity](ACTION.md) yields $a^2J=24h_{\rm one}$ **if** the inferred lengths give a common conformal spatial metric. The one-exposure response is
$$
 \frac{s F}{7}=\frac{3\pi}{28}\frac{4s F}{3\pi}.
$$
On the same proper-clock, signed stress and area units as [the reference theorem](Units.lean), [Local.lean](Local.lean) therefore gives
$$
 J=\frac{3\pi}{28}(8\pi G_N\,\delta\rho).
$$
The ten-normal implication is componentwise at the common event if those surveys describe the same source and ruler. The multiplier is $0.3365992$ for this controlled instrument. A different accepted-report budget or angular gate can change it. This determines neither an absolute Newton constant nor a new value in nature.

For the ideal mode the corresponding fixed-volume area change is
$$
 -\frac{\delta A|_V}{8\pi a^2}
 =\frac{2R^4\sqrt{1-R^2}}{105}|b|^2 .
$$
A [three-sign journal](LOCAL_ENTROPY.md) can realize the matching slope on its stated domain. Using this reduced disclosure for entropy leaves the previous area coefficient in the stationarity test. Using the original entropy instead would require changing that coefficient. Neither replacement demonstrates a physical area law. The equality between local exposure and a measured angular response is now testable at the actual gain. What is still missing is evidence that freely transported matter, independent ranges and proper clocks follow that response, and that the complete source rather than the selected interval carries the stipulated gravitational stress.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -Werror -m "$m.filtered"
.venv/bin/python -B -Werror -m "$m.local"
.venv/bin/python -B -Werror -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_filtered"
~~~
