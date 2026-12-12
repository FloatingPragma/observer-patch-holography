# Can an almost perfect signal guarantee the work reading?

**[Does crossing the charge price change the interaction?](../local_threshold/README.md)** Using a raw clock beat as the work price misclassifies 25 of 325 comparisons. After calibration, changing the input from line 21 to 22 crosses the price of the cheapest opening preparation. Forward events on line 16 rise from 2.035 to 4.301 per million. The empty-field comparison already predicts that rise and the joint half turn at count 20,857. A control diverts half the higher events at the same mean work. These simulated rates give no independent change in coupling or mass threshold.

**A very rare burst can preserve every mean work bill and fake an increase of 18% to 55% in the strength inferred from squared bills.** A delayed choice between reading the arriving pulse and checking a single work threshold closes this loophole for a bounded comparison. On both ordinary openings this second comparison gives unit strength at all 26 scales.

[Replay](study.py) · [Receipt](result.json) · [Independent checks](test_delayed.py) · [Source and timing](../private_transfer/README.md) · [Original energy test](../dressed_scale/README.md)

## The decision at count 13

Use the complete Level 1 chart of observer 0 from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The enrolment is archived. These are simulated follow-ups.

Keep the two ordinary openings at 5→21 and 14→32, reversing the second on a private half of trials. Keep the six colour holders 7, 23, 24, 15, 29, 35 and upper singles elsewhere. Start on the stationary gradient with fixed magnetic centre. Supply vacuum or one quantum on one privately chosen line. Each holder records whether its lower moved. Keep these reports private until the detector commits. On reversal the second movement bit is one minus the public final lower-location bit. Disclosing both would reveal the private orientation. The four movement words 00, 10, 01 and 11 each occur with probability 1/4 in each orientation. All subsequent contacts are quiet.

After thirteen matched continuing records choose independently between two incompatible detectors on each fresh copy. No advance information about the choice reaches the source or transit channel. Preserve the reports, release settings and guards of the [private comparison](../private_transfer/README.md). This delayed sampling identifies the same incoming ensemble for both tests. It does not measure both on a trial.

* At 52–56 use the calibrated pointer test. Its score bounds the probability of missing the predicted radiation target separately on every line, word and orientation.
* Have the whole chart compare final field work above the common vacuum to **initial stationary work plus one**, in [c5 work units](../../row_13/radiation_exchange/PROOF.md). Record whether it is smaller. The stationary changes have magnitude below .001. The first quantum costs more than 2.14. Even with absolute comparator error .9 this bit means the outgoing radiation is empty. The reader needs no frequency sorting, knowledge of the incident line or fine zero-work resolution.

The work convention, comparator, initial reference, choice isolation and detector calibration are supplied. This test needs the individual target scores in the [receiver study](../private_transfer/study.py). A common precision claim for an untested superposition would be weaker.

## Predict the work bit from a separate receiver

Obtain complex amplitudes $a,b$ from the two independent sharp impulse standards at 52–56. Put $C_j=\Re(\bar a_j b_j)$. For orientation $s=±1$ and movement word $h=(x,y)$ the ordinary displacement power is $p_{sh}=|xa+syb|^2$. Let $V_{sh,0}$ and $V_{sh,j}$ be the empty frequencies on vacuum and incident line $j$. Moving the creation operator through the displacement gives the held predictions

    V₀ = exp(−Σ p),       Vⱼ = V₀ pⱼ.
    Rₛⱼ = Σₕ (Vₛₕ,ⱼ / Vₛₕ,₀) / 4,       Gⱼ = (R₊ⱼ − R₋ⱼ) / Cⱼ.

The ratio removes the probability of leaving no spectator radiation. No movement or empty outcome is discarded. Each word has its own vacuum standard, all above .93. Averaging gives $R_{sj}=(|a_j|^2+|b_j|^2+s C_j)/2$. A common multiplier on both sharp powers therefore appears directly in $G_j$. For a general channel this is an operational contrast. It need not identify a unique microscopic parameter.

For both moves on line 7 the predicted empty frequencies are .010899 and .000000816. On line 19 they are .0000153 and .007865. Every prediction matches the propagated record within $2\times10^{-12}$. Both the bounded and squared-work gains equal one to $10^{-6}$ after calibration. An independent numerical check exponentiates the one-line generators and multiplies all 26 amplitudes.

For a falsifier multiply each radiating amplitude by $\sqrt{g_j}$ while leaving the charge shifts unchanged. Take $g_j=1+e_j^2/(e_j^2+e_{13}^2)$ using calibrated work quanta $e_j$. This places half of the asymptotic change on line 13 by design. Both tests recover the rise from 1.1821 to 1.5545. This changed response serves only as a control.

## What receiver precision actually implies

Let the incoming projection failure on the receiver branch be at most $ε$ per conditional preparation. For any predicted binary probability $q$, set $u=\arcsin\sqrt q$ and $v=\arcsin\sqrt ε$. By fidelity monotonicity, the actual probability is between $\sin^2(u-v)$ and $\sin^2(u+v)$ after clipping the angles to the first quadrant. Widen by an additional absolute rate error, clip to [0,1], divide each numerator interval by its positive denominator interval, then take the oriented difference. The replay allows $4\times10^{-12}$ for rounding of the predicted rates and signed reference, and pads the final intervals by $10^{-8}$.

| Receiver failure | Additional absolute rate error | Lines excluding the planted gain |
|---:|---:|---:|
| $6\times10^{-11}$ | 0 | 26 |
| $6\times10^{-11}$ | .0001 | 14 |
| .000001 | .0001 | 11 |

At the first precision 25 intervals stay within .05 of unity. Line 10 has a small signed calibration and permits about .781 to 1.219. Even the last precision excludes the planted response at line 13 with an upper limit below 1.20. These are conditional tolerances. No physical sample precision has been achieved.

## A counterexample for unbounded bills

The same logic cannot bound arbitrary energy moments. For example, independently adding a million quanta on one line with probability one in a million changes any binary probability by at most one in a million while adding one whole quantum to the mean. At fixed positive failure allowance the mean increase has no finite upper bound if the added count is unrestricted.

Even an exact mean would leave an ambiguity. Consider an alternative transit channel acting **before either detector is chosen**, with no input settings or destination information. With probability $η=10^{-13}$ it reads the radiation numbers and prepares new number words. Otherwise it passes the field unchanged. Every binary probability changes by at most $η$. Even the normalized pointer signs change by at most $2η$. The channel leaves the charge holders fixed.

On that rare branch, independently at each line, keep $n=0,1,2$ unchanged. For $n≥3$ use a lottery with probability $r_j$ and otherwise keep $n$. The lottery returns 2 or $H=n+K n(n-1)$ with probability $(n-2)/(H-2)$ of the high outcome. Its mean is $n$ and its variance is $K n(n-1)(n-2)$. This preserves every conditional mean work bill, every empty flag and every [zero-work event](../dressed_scale/README.md) on the tested inputs. Two or more outgoing quanta can never give zero work here. The channel may change electric amplitudes on its rare branch.

Write $Q_{s,j}$ for the unconditioned mean of the squared change of total field work. The old gain is the signed difference of $Q_{s,j}-Q_{s,0}$ divided by $2 e_j^2 C_j$. Independent lotteries keep cross moments of different occupations unchanged. Their added conditional second moment at line $j$ is

    η K rⱼ eⱼ² ⟨n(n−1)(n−2)⟩.

For a displaced vacuum the factorial moment is $p_j^3$. A displaced incident quantum at $j$ adds $9p_j^2$ by expanding three annihilation operators after the shift. The forward minus reversed difference of the four-word average of $p_j^2$ is $2(|a_j|^2+|b_j|^2)C_j$. Thus the excess gain is exactly

    9 η K rⱼ (|aⱼ|² + |bⱼ|²).

With $K=2\times10^{16}$ one can choose $0<r_j<1$ to imitate **every** planted gain. The bounded gain remains one. This construction is deliberately extreme. It is an identifiability control, outside the ordinary law. It does not reproduce every unbounded moment separately. A physical bound on large bills could also protect the old inference. For example, cap a squared bill at $T$ and give an independent upper bound $b$ on the expected discarded excess for both distributions. The error in its uncapped mean is at most $T\sqrt ε+b$. Receiver fidelity alone supplies no such $b$.

## Where this leaves scale

Under the actual fixed ordinary schedule the [sharp-word theorem](../free_response/README.md) gives no incident dependence of the movement probabilities and only a common rotation plus displacement on each word. Thus there is no extra gain in this comparison. The [first active stationary price](../dynamic_scale/README.md) of .202919 and both isolated stationary prices near .251 lie below all 26 probe quanta. None identifies the planted scale. A physical onset would need its own prediction and an observed change beyond the calibrated overlap. No row promotion follows.

[Data](result.json) use integers scaled by $10^{12}$ for rates, work quanta, gains and intervals. Lists of 27 rates start with vacuum. The 00 row is exactly (1,0,…,0). The two single-move rows are common to both orientations. From the RER root omit `--mounted` for the deposited chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.delayed_work
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_delayed"
~~~
