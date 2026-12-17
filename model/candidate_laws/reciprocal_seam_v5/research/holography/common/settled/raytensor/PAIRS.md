# H can recover the signed angular profile without the station label

[Plan](PAIR_PLAN.md) · [Count generator and decoder](pairs.py) · [Two public count tables per question](pairs.json) · [Independent tests](test_pairs.py) · [Addressed prediction](FOUR.md)

**2a · Minimal comparison.** In the [v5 matched pilot family](README.md#2a--who-compares-what), hide all 57 addresses. Send the public active label or blank with two fresh high-bit answers from the same hidden setting. H can recover the whole six-coefficient angular profile from the resulting frequencies. One such answer cannot distinguish the two interventions. The result requires a common preparation of the pilots. Independently shuffling the second pilot destroys the signal.

**2b · Prediction.** On the eleventh tilt the estimate changes from positive at the centre to negative on the displaced cut. This is a change in the calibrated fixed-volume response. There is no new identification of a proper ruler. Projecting a mean profile by signed arithmetic does not implement a positive admission rule on individual reports.

## What reaches H

Use Level 202 v5 job `20261216-v5-r13952-02`, shot 0, fork 204. The [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Use the [same six-home signal and eight-home pilots](README.md). The AC shutters and their complementary pair set the marked exposure. Count one opportunity after preparation. Clock duration is absent from the decoder.

The preparation controller selects $v$ privately with the four orbit masses and uniform settings within each orbit. Draw the activated D, B or blank report of the [paired experiment](experiment.py). On fresh independent copies at that $v$ ask two signed high-bit questions, one along each requested axis. Each copy is made by repeating the classical program. The signed convention and the routing are applied at the sending end. H at 1600534556 compares just the two binary answers, the ternary label and the public choice of axes. This is an ideal channel for the results of local questions. The simulation verifies the pilot programs and samples the outcomes. Transmission, preparation costs, delays and resets are outside this information comparison.

For each intervention H receives a separate table. The two sign rows are ordered $--,-+,+-,++$ and columns are D, B, blank. H has no cross-intervention pairing indicators. No source or pilot address, low-bit outcome, time tag or flag for a successful filter is delivered. The algorithm uses a common uniform and common auxiliary signs across interventions to reduce variance. Its paired draw is private. Unpaired experiments have different uncertainty.

## Why two answers work

Let $D$ now denote an unknown symmetric three-by-three matrix. The normalized activation change is $F(v)=\operatorname{tr}(D)/6-v^tDv$ with the same gain correction $18/d^2$ on the difference as before. In the sharp experiment $D=bb^t$. The receiver need not impose that restriction. The stationary measure has $\mathbb E F=0$ and $\mathbb E[vF]=0$. Every one-sign outcome is affine in $v$. Therefore every joint probability of the label and one sign is identical in the two interventions. This remains true with random choices independent of the private setting, and with any single two-level effect whose probability is affine in these sign means. It need not hold with access to the other rails or another observable of the word.

For axes $i,j$ let the answers be $S_i,S'_j\in\{\pm1\}$. Given $v$ these have product mean $v_i v_j$ and are independent of activation. H records the product on active outcomes and zero on blank. Across the two interventions let $M_{ij}$ be the normalized change of its mean. By the [fourth moments](README.md#four-pilots-integrate-the-needed-moments-exactly),
$$
 M=\mathbb E[vv^t F(v)]=-\frac{D}{24}+\frac{\operatorname{tr}D}{144}I,\quad
 \operatorname{tr}M=-\frac{\operatorname{tr}D}{48},\quad
 D=-24 M-8(\operatorname{tr} M)I .
$$
This works for all centred quadratics, including off-diagonal terms. Six independent scalar comparisons are minimal for this six-dimensional linear family, since fewer leave a kernel. Two fresh signs are minimal for an activation-sensitive comparison on the stated interface.

## What the comparison gave

Use $v_*=(1/2,1/2,0)$ in the reversed XY frame. The [local normalized reading](REGION.md) is $6F(v_*)$ for this even sector, with $\operatorname{tr}D$ at the centre. This is the expectation of the even projection of a displaced reading. It includes no inferred odd mode. The [single-ball experiment](FOUR.md) retains its empirical odd sampling noise.

| Signal | Origin | Displaced |
|---|---:|---:|
| Sharp | 1.37970 ± .18208 | −1.57036 ± .17032 |
| Independent mixture | .66287 ± .18208 | .64164 ± .17032 |
| Second pilot shuffled | −.00436 ± .18208 | .00304 ± .17032 |

The independent four-profile estimate for the sharp displaced reading was −1.56727 ± .02729. For every one of the 33 simulated settings the six matrix entries, both normalized readings and six one-sign differences lie within their sampling bounds. These tests use fresh count draws. They were designed after observing the addressed experiment.

**Sampling.** For a hidden station put $m=\Pr(|Y|=1)$, $h=\mathbb E[Y\mid v]$, $\bar h=\mathbb E Y$. In the paired sampler the difference of active indicators has probability $m-(m^2+h\bar h)/2$ of being nonzero and mean $(\bar h-h)/2$. Multiply each conditional label probability by $(1+xv_i)(1+yv_j)/4$, or $(1+xv_i)/4$ for a shuffled second answer. The simulator sums those probabilities over the hidden stations using rational arithmetic **before** the multinomial draw. The counts never require an observed address.

Use $n=\lceil2^{34}/d^2\rceil$ virtual offers per question, up to about $5.75\,10^{12}$. These are analytic aggregate simulations, independent of archive size. The [Bernstein bound](README.md#statistical-scope-and-replay) applies to the six weighted pair differences with factor $18/d^2$ and $x=29$ in place of 26. A bounded sign multiplier leaves its variance bound intact. The union exception is at most $2\cdot33\cdot14 e^{-29}<3\,10^{-10}$. The proof of one-sign blindness is exact even without a finite sample. Both the uncertainty and the minimality statement depend on the specified observer interface.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -Werror -m "$m.pairs"
~~~
