# Can a reader follow every line and miss the quantum signal?

**[Can a rare burst fool the work test?](../delayed_work/README.md)** A rare burst in a control preserves average bills but raises the apparent strength inferred from their squares by 18% to 55%. After release choose between reading the pulse and checking whether the outgoing radiation is empty. The second test recovers equal strength on all 26 lines. With protected inputs and the stated precision it rejects a planted increase. The model gives no independent onset on these preparations.

**Yes if the opening direction is public.** A relay can read which of 27 orthogonal signals arrived and prepare it anew. Every individual test passes, even for the two-charge work fluctuations. Keeping just one other preparation private tests what that strategy loses. On the same pair of openings a receiver at 52–56 can check coherent transmission across all 27 directions.

On the calibrated model probabilities, the bound for retaining **any superposition of vacuum and the 26 one-quantum directions**, including one entangled with an untouched reference, exceeds **94.87%** in the forward displaced coordinates. The bound assumes the protected inputs, detector and precision below. A scale-dependent phase invisible on every forward probe fails the private test. The measured two-charge strength remains constant after accounting for the two ordinary writes.

[Calculation](study.py) · [Receipts](result.json) · [Independent checks](test_transfer.py) · [Two-charge comparison](../dressed_scale/README.md) · [Two-input principle](../../row_04/private_signal/README.md)

## One preparation shared by the two experiments

Use release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart is archived. The signals, work bills and detector comparisons are simulated follow-ups.

Keep [both openings](../dressed_scale/README.md) at one appointment. Put the double at 5 opposite the vacancy at 21. Choose a fair private bit $i$ at 14–32. For 0 use a double at 14, vacancy at 32. For 1 reverse those stocks. Keep colours at 7, 23, 24, 15, 29, 35 and upper singles elsewhere. Prepare the matching stationary gradient and zero magnetic centre. Independently choose vacuum or one quantum in a private line $j$ of the calibrated sphere. The single-line preparations are supplied.

Let $x,y$ indicate a final lower at 21 and 32. Retain all four equally frequent reports, including both collar values at each contact. Let $a,b$ be the displacement amplitudes calibrated separately for positive writes of three on the two seams. In either orientation, for each final report the released field displacement is

    dᵢ = x a + (y−i) b.

After release all material contacts are quiet. There is no reversal, drive, reset or interaction with the retained records. Use ages 0, 1, 4, 13, 37, 150 and 1024 on matched c3 and c6 continuing counts. At age 13 use fresh trials also for the [unconditional work comparisons](../dressed_scale/result.json). A destructive receiver and the work meter do not share a trial.

Give the transit channel the public appointment, age and final lower locations x and y. A transfer flag at the second contact would disclose the private direction given y. Keep it private. The guarantee applies to the receiver trials. Applying it also to work trials requires delaying that detector choice until after transit or independently verifying a common channel. Require one channel for each fixed age and labels, independent of the private input choices except through the one released field. Exclude correlated memories, the preparation journal, the original gradient and collar orientation, repeated copies with the same choice, and any leak of the incident line. Independent choices are revealed **after** the receiver commits. These are real restrictions. The initial stationary reading could disclose the orientation. The channel comparison begins after release, with matched independent incoming trials. No assertion of secrecy against an observer monitoring preparation is intended.

## A separate receiver and a held signal

The [52–56 receiver](../../row_04/local_flight/README.md) uses the [53 existing times](../../row_04/ordinary_signal/measure.py) through its following 1019 records. For the linear calibration, the real columns are the constant, real and negative imaginary parts of the 26 local vacuum waveforms. The inverse separates the stationary part and the two quadratures of each line. The vacuum and sharp write standards are independent of every scored trial. The calculation uses the declared canonical calibration, measured angles and a trusted evolution **during** the detector window. No such evolution is assumed in the preceding transit.

Apply the inverse to the first 53 samples of each sharp standard. Divide the two dynamic coordinates by two to recover each complex amplitude. Predict the forward minus reversed change in electric means, each relative to its own initial reading. The first difference is at four counts, −.000502972 in raw thirds. It is +.076073706 at 13 and −.158111668 at 150. All outcomes enter the mean. Independent real seam and face evolution checks the traces. This is a delayed change from the initial readings. The initial readings themselves differ.

From the same calibration predict the joint zero-work rate for $s=+1,-1$ and $p=|a+s b|^2$. The vacuum prediction is $\exp(-\sum p)/4$ and incident line $j$ multiplies it by $(1-p_j)^2$. Both sets of 27 rates match the separate work records within $6\times10^{-12}$. Divide the signed excess noise from [all bills](../dressed_scale/README.md#predicting-the-joint-rate-from-inclusive-fluctuations) by $\Re(\bar a_j b_j)$ from **this receiver**. The gains agree with one within $10^{-6}$. Those bills alone admit the parity control below.

## What the binary detector checks

At each age $n$ compare the output with the free target, a number word displaced by $R^n d_i$ with $R$ the calibrated rotation. Use the [one-pointer method](../../row_04/local_flight/README.md#calibrate-a-local-probe) on individual lines. A real weight vector on the 53 slots synthesizes a unit quadrature at any angle while rejecting the constant. Each inverse row has absolute sum below 130. The same pointer couples across the window. The commutators are scalar, so time ordering contributes a common phase. Read a random X or Y sign. Subtract the target displacement as a rotation of the **pair of sign averages** in the analysis. This requires no actuation at the detector based on a private input.

For squared pulse size $t$ average the corrected real sign over a uniform angle. In the target displacement coordinates the contribution from occupation $m$ is $e^{-t/2}L_m(t)$. Average over $t$ with weight $e^{-t/2}L_k(t)$ to obtain the probability of occupation $k$, by Laguerre orthogonality. Use $k=1$ on the chosen incident line and 0 elsewhere. For vacuum use 0 everywhere. To choose settings independently of the sender, sample the line uniformly and the size from an equal mixture of the two normalized absolute weights. Reweight X and Y records for each desired average after disclosure. The normalizations are 2 and $8e^{-1/2}-2$. Above $t=96$ score a fair sign. The dropped integral per line is at most $194e^{-48}$.

Sum the 26 marginal miss probabilities. By a union bound this score bounds failure of the full target projection for arbitrary inputs. For the forward simulation the exact uncut integral when the residual displacement has powers $r$ gives

    vacuum score = Σ(1−exp(−rₖ)),
    line j score = vacuum score + exp(−rⱼ) rⱼ (2−rⱼ).

The script takes this integral analytically. A separate check integrates the pointer signs numerically. Across every label, orientation, age and line the largest nominal score is below $10^{-20}$. With total error per normalized sign average at most $10^{-12}$ including calibration and centring, use projection error $ε=6\times10^{-11}$ per setting and label. This stringent resolution is conditional. No shot precision of this size has been achieved. The compact table gives control averages across the four label reports for vacuum and lines 7, 24, 26, with forward and reversed records separately.

## One private input connects 27 orthogonal directions

Fix age and labels. Factor out the common displacement $d_0$ at entry and $R^n d_0$ at exit. The forward vectors $u_j$ form an orthonormal family. A relay can measure this index and prepare its target perfectly. It could destroy all coherence between indices. Include just **one** more input, the reversed vacuum $w=D(-b)|0\rangle$. If $B=\|b\|^2$, its overlaps with the forward vectors have moduli

    exp(−B/2) times 1, |b₁|, …, |b₂₆|.

All exceed .00121. The ideal targets have identical complex overlaps on choosing their phases by the same free rotation. Each line links that index to the extra input. The [nonbridge rank argument](../../row_04/local_flight/README.md#why-one-seam-suffices) guarantees a nonzero coefficient on this chart. A dark line could retain an undetected relative phase.

Use an isometric dilation $V$ of a general quantum channel and denote each ideal target by $v_j$, including index $w$. Write

    V uⱼ = vⱼ ⊗ zⱼ + rⱼ,     (⟨vⱼ| ⊗ I) rⱼ = 0.

Since the actual input and output each have projection failure at most $ε$, contractivity and the triangle inequality for purified distance give $\|r_j\|^2\le d=4ε$ on the ideal input. Compare the inner product with the extra input before and after the isometry. The two single-error terms cost at most $2\sqrt d$ and the double error costs $d$. Dividing by the overlap $c_j$ gives

    ‖zⱼ−z_w‖² ≤ 2(2√d + d)/|cⱼ|.

For any normalized superposition with arbitrary untouched reference, replacing every $z_j$ by $z_w$ costs at most the maximum square root of this bound in vector norm. The ideal outputs are orthogonal. The residuals together cost at most $\sqrt{27d}$ by Cauchy. Projecting away from the ideal joint output kills the common term. The resulting **failure probability** is bounded by

    (√[2(2√d+d)/.00121] + √[27d])² < .05125.

This tests the channel even though no superposition or reference was sent. A measure-and-prepare relay cannot attain it. On a maximally entangled probe its output is separable, with overlap probability at most 1/27 by Cauchy on each product term. The particular forward index relay with a single residual projector and replacement of that residual by the normalized projection of $w$ would achieve .93172 on the reversed vacuum.

## What the other 26 settings can still falsify

Hold back **every reversed one-quantum test**. For $h_j=D(-b)|1_j\rangle$, moving the raising operator through the displacement gives squared projection onto the forward code

    pⱼ = exp(−B) [1−(1−B)|bⱼ|²] > .9578.

Taking the angle to the normalized projection at entry and exit costs at most $2\arccos\sqrt{.9578}$. Add the channel error angle $\arcsin\sqrt{.05125}$. Squaring the cosine gives a held probability lower bound above .6412 on an ideal reversed input. The held detector actually resolves the ideal target on all 26 preparations in the model, to the stated conditional precision.

Even perfect calibration on the 28 vectors need not fix these held outputs. Let $P$ project onto their span. Orthogonalizing the reversed vacuum against the forward code gives

    tⱼ = ‖P hⱼ‖² = pⱼ + exp(−2B) B² |bⱼ|² / [1−(1+B)exp(−B)].

With exact agreement the channel is ideal on this span by the common-environment proof. The angle bound is now $(2t_j-1)^2$. Applying $2P-I$ before the ideal transit attains it simultaneously on every held probe, giving .8656 to .8944. This alternative preserves **every** comparison on the calibration inputs. A separate Gram solve checks the projection.

## Which alternatives the observers can reject

* **Changed preparation.** The control called `changed` uses the modified line gains of the two-charge comparison. It changes overlaps between the preparations and tests detector sensitivity. A common transit channel on the protected inputs could not reduce their overlaps in that way.
* **Every linear mean agrees.** Add a fair random extra displacement $±R^n b$. All electric means agree. Its added power enters both orientations equally and cancels from their signed one-quantum excess-noise difference. Its smallest detector score exceeds .035. It need not match individual energy distributions.
* **Every energy distribution agrees.** Apply radiation parity only when $x=y=0$. It commutes with the full work detector. Forward signals in that branch are number words, so every forward test still passes. The reversed vacuum score averaged over labels exceeds .035. Stopping the transit or waiting one additional count also fails the age-13 comparison.
* **A hidden scale-dependent phase.** In forward displacement coordinates rotate each line by $k/(9+k)$ with $k$ its seam eigenvalue. This planted process fixes every forward density and costs over .006 on the reversed vacuum score. More generally suppose transit maps coherent inputs to coherent outputs with diagonal complex amplitudes $g_j$ relative to free propagation and an arbitrary common offset. The overlap formula bounds each of the two vacuum amplitude errors in norm by $\sqrt{-\log(1-4ε)}$. Subtract to cancel the offset. Then $|g_j-1|\le 2\sqrt{-\log(1-4ε)}/|b_j|$, below .026 even on the weakest line. This narrower bound is conditional on that channel class and the calibrated input amplitudes.

A single local receiver thus tests timed quantum transmission on the **same** preparations used to price the charge interaction. The bound constrains transmission after release. It cannot turn that transmission into a charged threshold. The held change in zero-work probability still follows from the ordinary displacements, with no additional running or independently predicted onset. Preparation, isolated channel, detector and timing remain supplied. No material motion beyond the primary write or change in row standing follows.

In [result.json](result.json) amplitudes, overlaps, probabilities, scores and gains are rounded to units of $10^{-12}$. Use the RER root. Omit `--mounted` for the deposited chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.private_transfer
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_transfer"
~~~
