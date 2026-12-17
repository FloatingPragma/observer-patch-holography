# The central action ticket predicts a held tilt

**2a · Measurement.** H can infer the sharp ray's normal response from a single aperture without receiving pilot addresses, sign answers or exposure flags. The eleventh setting tests the ten-setting prediction on fresh simulated copies. Independent mixing separates this response from the unsigned admission rate. Shuffling destroys it.

[Plan](MASK_PLAN.md) · [Generator and reader](mask.py) · [Count record](mask.json) · [Checks](test_mask.py) · [Conditional gravity test](BALANCE.md)

Use the [registered homes and exposures](../README.md#2a--who-compares-what) of v5 Holographic World, Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The archive fixes the opening. The counts simulate follow-up measurements after heralded preparation. Every subsequent filter miss counts as zero. H at 1600534556 compares receipt frequencies. There is no elapsed-time estimate.

## One journal

For each proposal draw $y_j$ with the [frozen receiver probabilities](../screen_sites.json) $a_j$ and a hidden pilot $v_i$ with the four-orbit weights $w_i$. Use the [two-sign admission](../UNIFORM.md) on fresh copies at that same pilot. Its probability is $(7/32)K(y,v)$ with
$$
K=\tfrac27[3(1+y\cdot v)^2+(1-|y|^2)(1-|v|^2)] .
$$
Each receiver averages exactly $7/32$ so admitted pairs have law $a_j w_i K(y_j,v_i)$. Count rejected proposals separately. An admitted receiver discloses at threshold
$$
b(y)=W_B/s_y=\frac{[1-\sqrt{1-R^2}/s_y]_+}{R},\qquad
s_y=\sqrt{1-|y|^2},\quad R=1/8 .
$$
Only ten of the sixty receivers have positive tickets. The disclosure probability $B=\sum_j a_j b_j$ is $0.00008336003479$. All other admitted outcomes are waits. This uses the action ticket alone. The [larger aperture ticket](../SCREEN.md) would multiply the entropy difference by $3\pi$.

Use [the paired intervention](../PAIRS.md) with common ranks, disclosure and D/B coin. The raw activation switch $1/2\pm(Y'-Y)/4$ gives $p_\pm(v)=1/2\pm d^2 F_b(v)/36$ at filter gain $d$, with $F_b(v)=|b_n|^2/6-(b_n\cdot v)^2$ for normalized signed vector $b_n$. The two separate public histograms are ordered $+,-$, each with D, B and blank. H sees the common wait count and no private pairing. The independent mixture repeats fair opposite polarizations on separate signal copies. In the shuffle control both admission signs use a fresh common pilot independent of the activation pilot, preserving the admission and exposure marginals.

For complementary active probabilities the binary entropy terms cancel, including after pooling disclosed receivers. The extra fair D/B bit therefore gives $S_+-S_-$ exactly equal to the difference of active probabilities per admitted report. The same linear contrast of counts estimates that difference without a plug-in entropy bias.

## What the coefficient means

**2b · Conditional inference.** The [pilot moments](../SCREEN.md#2b--area-at-fixed-volume) imply $\sum_i w_i K(y,v_i)F_b(v_i)=F_b(y)/28$. For $r=\arcsin R$ the polar average in the calibrated receiver measure yields
$$
 C=\frac{16}{28\pi R}\int_0^r
 \sin^2t\cos t(\cos t-\cos r)
 (1/6-\sin^2t/3)\,dt
 =\frac{2}{315\pi}R^4\sqrt{1-R^2}.
$$
Thus in bits, $\epsilon=1/36$ gives $(S_+-S_-)/(2d^2)=\epsilon C s_n$ where $s_n=|b_n|^2$. H estimates $s_n$ by $18(N_{-,\mathrm{blank}}-N_{+,\mathrm{blank}})/(N d^2 C)$ with $N$ admitted proposals. The [normal decoder](../Ray.lean) inverts the first ten estimates for the symmetric tensor and predicts $(9,4,-4,0)/7$.

| Input | Ten-setting forecast | Held action ticket | Independent unsigned pair |
|---|---:|---:|---:|
| Sharp $(3/5,4/5,0)$ | 1.36779 ± .07452 | 1.37169 ± .04057 | 1.37222 ± .00071 |
| Independent mixture | .65512 ± .07452 | .65102 ± .04057 | 1.65302 ± .00071 |
| Admission shuffled | −.01213 ± .07452 | −.00014 ± .04057 | unchanged by design |

The [independent bank](../receipt.json) measures $E^2$. For the sharp ray both tests predict $(41/35)^2$. For the mixture the ticket gives $32/49$ and the unsigned prediction is $81/49$. The shuffle leaves the activation contrast averaged to zero. The simulated counts cover all three predictions. The sharp rest estimate is $1.00267\pm.01938$. The tensor is reported in order $00,01,02,03,11,12,13,22,23,33$.

This fixes the **screen input** on the specified quadratic profiles. The matched copying, apparatus gains, signal and reference preparations, angular chart, weights and threshold are supplied. A fixed list of receivers cannot measure a limit of shrinking balls. Inferring a local coefficient uses the profile restriction. No independent clock, proper area or gravitational coupling is inferred by these counts.

## Sampling and error

The proposal budget is $\lceil(32/7)2^{54}/d^2\rceil$ per frame, at most $2.754\,10^{19}$ virtual proposals. The simulation integrates hidden histories in rational arithmetic before independent binomial splits in blocks of at most $2^{49}$. These are grouped count draws, with no claim of that many archived events. Decimal weights are normalized exactly. The ticket square root is rounded down at 64 fractional bits, bounding ticket error by $2^{-61}$. The six resulting quadratic coefficients agree with $C\delta_{ij}$ to $10^{-17}$ each, including decimal quadrature error. $C$ is stored within $10^{-21}$. The two probabilities for nonzero paired differences after binary64 conversion are checked to total error below $10^{-18}$. With $d\ge7/128$ and $\|b_n\|_1^2<14$ the resulting bias per normal is below $3\,10^{-8}$.

Condition on the admitted totals. For each frame let $A=18/(d^2 C)$ and $p_*=\min(1,d(\gamma+\sqrt{\gamma^2-1}))$. The squared paired difference is one only on disclosed disagreements, whose probability is bounded by $Bp_*^2+10^{-18}$ using [the paired variance bound](../README.md#statistical-scope-and-replay). For a linear contrast with coefficients $c_i$ take
$$
 V=\sum_i c_i^2 A_i^2(B p_{*,i}^2+10^{-18})/N_i,\quad
 L=\max_i 2 |c_i| A_i/N_i .
$$
The Bernstein half-width is $\sqrt{60 V}+20 L+3\,10^{-8}\sum|c_i|$, rounded outward with $10^{-9}$ padding. For the independent unsigned estimate use $V=p_*^2/(Nd^4)$ and $L=1/(Nd^2)$. For 69 ticket contrasts plus two unsigned checks the union exception is at most $142 e^{-30}<1.4\,10^{-11}$ under the stated sampling law. No additional calibration uncertainty or guarantee about random-number software is included.

Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -Werror -m "$m.mask"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mask"
~~~
