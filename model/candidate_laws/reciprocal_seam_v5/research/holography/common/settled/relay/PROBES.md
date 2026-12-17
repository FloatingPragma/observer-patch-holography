# Can one calibrated probe supply the missing area?

**2a · The answer changes on the correct arm.** In the [balanced exposure](PAIR.md) both charges detect the side of the neutral single. The two fractional responses differ. A common proper area cannot be proportional to these two probabilities with fixed, probe-specific gains and no offsets.

[Preparation and controls](pair.py) · [Counts](pair.json) · [Geodesic calculation](round_ball.py) · [Intervals and radii](round.json) · [Source and entropy](README.md) · [Independent tests](test_relay.py)

## One extra question on each arm

Use the [same v5 Level 202 primary](README.md#records-before-the-experiment) and [five-home pilot](../pilot/README.md). On independent copies isolate AC and BD for a single release each. Record positions sharply, then restore the pilot tree. Initially E holds the charge on blank links. Until it moves, one occupied neutral pair gives the two endpoint alternatives with equal probabilities. The empty pair gives a deterministic report. After recording, every starting mixture on one side therefore gives the same pilot probabilities. Retain the first E answer. At the second AB crossing read $J$, the probability of finding the pilot on the BD side.

| Stock at E | $J$ given A or C | $J$ given B or D | Fractional decrease per unit increase of $x$ at $1/2$ |
|---|---:|---:|---:|
| 1, positive control | 0.4062203806 | 0.3602724359 | 0.1198913903 |
| 5, negative | 0.4038623298 | 0.3666436109 | 0.0966085191 |

The predicted rate is $(1-x)J_A+xJ_B$. The first crossing and the incoming location intensities are matched. Leaving out the sharp stop or using two visits instead of one retains within-side differences. Marking the incoming side again at AB erases the dependence on $x$. This is an interference effect. The [survival experiment](../residence/README.md) distinguishes a positive answer after crossing from a new entry.

The saved simulation uses $2^{26}$ independent binomial trials at each corner for each charge, seed 2026121705. The standard error of each proportion is at most $1/(2\sqrt N)$. A,B predict C,D. The difference of two proportions exceeds $8/\sqrt N$ with probability at most $4e^{-32}$ under the matched hypothesis by a union bound at $4/\sqrt N$ each. The direct operator calculation establishes equality within each pair. The samples check its consequences. None of the binomial trials came from the single archive shot.

## Which entropy?

Every extra monitored step on the occupied arm adds one fair bit conditional on all preceding positions. Include the primary position. With $m$ additional steps, either side has $2^{m+1}$ possible records. D sees the arm plus all BD bits on that arm, while all AC records look alike. At the fair reference the derivative of D's entropy per unit $x$ is $(m+1)\ln2$ and the expected exterior log count is $(1-x)(m+1)\ln2$. At $m=1$ the slope is $\ln4$. Using only D's primary observation gives $\ln2$. The primary entropy slope divided by the decrease of $J$ is 15.08549 for the positive pilot and 18.62362 for the negative one. Retaining both interior bits doubles those values. The fractional change of $J$ would be identical for both charges if $J$ were only a constant times one proper area at fixed volume. The calculated rates exclude that identification. Further independent calibration remains possible.

## What space contracts

**2b · A test of one spatial interpretation.** With one extra monitored step, AC has four histories. Hold $x$ and the conditional BD measurements fixed. Vary the four conditional AC probabilities $y_i$ subject to $\sum y_i=1$. The Fisher metric of the joint alternatives restricts to
$$
 (1-x)\sum_i dy_i^2/y_i.
$$
The map $y_i\mapsto 2\sqrt{(1-x)y_i}$ gives the round positive orthant of a three-sphere of radius $a=2\sqrt{1-x}$. Its curvature is $K=1/a^2$. This measures statistical distinguishability. Access to all three tangent directions requires reweighting complete histories. Merely varying the initial AC split while the next gate stays fair gives one direction. The exterior dimension with $m$ extra visits is $2^{m+1}-1$. Selecting $m=1$ supplies the three-dimensional example.

For a ball about the equal-history law, put $u=L/a\le\pi/6$, the angle to the nearest missing face. Write $s=\sin u$, $c=\cos u$, $f=u-sc$. Integration of the round area element gives
$$
 V=2\pi a^3 f,\qquad A=4\pi a^2 s^2,\qquad
 \partial_x A|_V=-8\pi[2s^2-3cf/s]<0 .
$$
Indeed $2s^3-3cf$ vanishes at zero and has derivative $3sf>0$. At fixed positive radius, decreasing $a$ decreases $a\sin(L/a)$ since $s-uc>0$, so the enclosed volume also decreases. At $x=1/2$, $\partial_x A|_V=-4\pi L^4/5+O(L^6)$. At initial $L=1/2$, increasing $x$ to $3/5$ leaves volume 0.51066356 after matching and changes area from 3.01285525 to 2.99339749. Keeping the original radius instead gives volume 0.50747770. The constant $\ln4$ slope by itself cannot supply the different area responses at several radii with one common gain.

The fractional area decrease at the reference is $2-3fc/s^3$. Its derivative has the sign of $f(1+2c^2)-2s^3c$, whose derivative is $4s(s-uc)>0$. The maximum on contained balls is 0.117203815. The positive probe exceeds it. The negative probe fits at $L=0.676069711$ in these statistical units alone. [A one-contact calibration](../metric/README.md) tests their physical scale. [The independent two-fork construction](../iso/README.md) gives another contracting geometry of observations. Neither result identifies these geodesic distances with the proper ranges used by matter, light and clocks.
