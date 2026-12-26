# Can the two hands use one modular interval?

**The original second hand cannot.** Its axis would require a bias of 0.91488. Mixtures of all twelve ordinary resets reach at most 0.84286 along that axis. A three-change hand can meet the requirement with three directions. The mixture needed to synchronize it is a calibration.

[Axis calculation](rate.py) · [Exact bounds](test_rate.py) · [First plan](RATE_PLAN.md) · [Correction](RATE_CORRECTION.md) · [Service](hand.py) · [Independent replay and ticket bounds](test_hand.py)

This is a Janus Balance constraint and apparatus test. Janus is the reference candidate and the final law is open. It addresses OPH-09. It asks for one modular step per common event on two local two-level effect algebras. The [first step](REVERSAL.md) uses its principal angle and the measured sign selection. Each reference must be a mixture of ordinary signed resets and generate the indicated turn on its own algebra. The [earlier experiment](CLOCK.md) established two responses to counts. That result stands.

## 2a · Bound the rate before choosing the source

Write $g=1/\sqrt5$ and $s=(1+g)/2$. A stationary qubit reference along the turn axis with bias $r$ has eigenvalues $(1\pm r)/2$. Its modular angular rate is $2\operatorname{atanh} r$. On the first hand with word $(0,1)$ the principal step is

$$
t=\frac{\arccos(-3/5)}{2\operatorname{atanh}\sqrt{s}}.
$$

A second hand of principal angle $\theta$ therefore needs at least $r_*=\tanh(\theta/(2t))$. Taking an extra full turn on the second hand can only increase the requirement.

### A bound in sharp comparisons

Let $Y_{ij}$ be the sharp contrast of preparation $i$ and question $j$ after its changes and let $G_{ij}$ be the unchanged contrast. For a proper rotation with axis $n$ and cosine $c$, the six unoriented axes have outer products summing to $2I$. Thus

$$
c=\frac{\sum_{i\text{ on six axes}}Y_{ii}-2}{4},
\qquad
Z_{ij}=\frac{Y_{ij}+Y_{ji}-2cG_{ij}}{2(1-c)}
=(u_i\cdot n)(u_j\cdot n).
$$

The second identity follows by adding the rotation and its inverse. Omit the identity rotation. For any triangle $F$ of mutually adjacent native directions, $\sum_{i\in F}G_{ij}\le 1+2g$ for every $j$. The opposite triangle gives the other sign. Any mixture giving mean $r n$ must obey

$$
r^2\le\frac{(1+2g)^2}{\max_F\sum_{i,j\in F}Z_{ij}}.
$$

For each word below we exhibit a mixture attaining the bound. On a maximizing triangle take the desired contrasts $z_i=(1+2g)\sum_{j\in F} Z_{ij}/\sum_{k,j\in F}Z_{kj}$. Give vertex $i$ on the triangle weight $(z_i-g)/(1-g)$. The tests verify nonnegative weights of total one, the full twelve contrasts and $z_i z_j=r^2 Z_{ij}$. They compute the responses by summing the compiled sign switches and independently by successive half turns. This is an exact calculation on the law. Nothing is fitted to the second clock.

| Word | Cosine | Squared maximum bias | Required bias | Maximum |
| --- | ---: | ---: | ---: | ---: |
| 0,1 | $-3/5$ | $(5+\sqrt5)/10$ | 0.85065 | 0.85065 |
| 0,1,4,5 | $-23/25$ | $(15+6\sqrt5)/40$ | 0.91488 | 0.84286 |
| 0,1,4 | $(-5+4\sqrt5)/25$ | $(235+78\sqrt5)/605$ | 0.66556 | 0.82263 |
| 0,1,8 | $(-5-4\sqrt5)/25$ | $(15+2\sqrt5)/25$ | 0.84231 | 0.88254 |

The original exclusion needs no rounded transcendental values. Its angle exceeds the first angle and its maximum squared bias is strictly below $s$. Even using the upper step bounds of 1.10409 and 1.00090 from the two calibration samples, the required biases exceed 0.8455 and 0.8782 respectively. This last comparison uses the exact second turn. Reassigning the number of events, allowing a different winding on the first hand, changing the reference family or using a larger algebra without these local modular restrictions evades the exclusion.

### Shortest replacement

Demand a second nonperiodic rotation with angle in irrational ratio to the first. Adjacent equal changes cancel. Up to native rotations and axis signs, one change or a palindrome of three gives a half turn, and two distinct changes give the first angle. The [enumeration](test_rate.py) leaves just the last two triples in the table.

To check independence for either triple, put $c=(-5\pm4\sqrt5)/25$. Its phase lies in $\mathbb Q(\sqrt5,i\sqrt{1-c^2})$. The norm of $1-c^2$ down to the rationals is $16^2\cdot41/125^2$, which is not a rational square. Thus $\sqrt{1-c^2}$ is absent from the real quadratic field and the phase field does not contain $i$. Its intersection with $\mathbb Q(i)$ is rational. A common nonzero power with the first phase $(-3+4i)/5$ would be $1$ or $-1$, impossible since twice the first cosine is rational and nonintegral. The triples are themselves nonperiodic since twice their cosine has nonintegral field trace and cannot be an algebraic integer.

### Fewest reset directions

For $(0,1,8)$ the maximum is reached on ports 1 and 7 with weights $s,1-s$. Every smaller bias down to zero is reachable by mixing that pair with a fair choice between 1 and its opposite 2. Two directions cannot give the required smaller bias. On the chosen ray the only two-port intersection is the maximum. Reversing the ray just exchanges opposites.

For $(0,1,4)$ the only pair reaches 0.64894 rounded up. Three ports containing opposites reach at most that value. For each other triple solve the three by three Gram system for coefficients of the computed maximum vector and divide by their sum. Keep nonnegative solutions. The six distinct radii are either below 0.65 or at the maximum. Hence four ports are needed. Mixing the maximum triangle with an antipode of one member suffices. The exact tests bracket the two target radii in $(0.665,0.666)$ and $(0.842,0.843)$ by rational Taylor bounds. This minimality concerns only these shortest words with the specified principal rates and ordinary resets.

### Which aliases remain?

The angle per change and the logarithmic gap of its reference are different quantities. For the three-direction hand even the finite ticket cut below gives an irrational **gap ratio**. Write $K=\mathbb Q(\sqrt5)$ and $h=(15+2\sqrt5)/25$. The two biases are $\sqrt s$ and $q\sqrt h$ with $q$ the nonzero rational fraction retained. The norms to the rationals of $s,h,s/h$ are $1/5,41/125,25/41$. None is a rational square. Thus adjoining the two square roots gives independent sign changes. If the gaps had rational ratio, positive powers of $(1+\sqrt s)/(1-\sqrt s)$ and $(1+q\sqrt h)/(1-q\sqrt h)$ would agree. Flipping only the second root would invert just one side of that equality, impossible since both bases exceed one.

The ticket cut still gives a strictly larger bias than the ideal setting. The derivative of the gap is $2/(1-r^2)<10$ throughout this second range. Its phase at the first step differs from the intended angle by less than $10/2^{64}$ but the difference is nonzero. The exact [two-frequency theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) needs vanishing defects and a common time law.

For an integer count error $n$ on the tested chart, suppose both normalized fringes refer to the **same** error with $|n|\le 11$. Then the expected sum of the two deficits bounds the chance of an incorrect count from above after division by

$$
\min_{1\le n\le 11} (2-\cos(n\alpha)-\cos(n\theta)),\qquad \alpha=\arccos(-3/5).
$$

The cosine recurrence gives a minimum between 0.08479 and 0.08480 at three counts for $(0,1,8)$. For $(0,1,4)$ the minimum is between 0.53837 and 0.53838 at nine counts. Spending one more reset direction would therefore improve this particular noise bound by a factor above six. These bounds concern the implemented change angles. This trial does not measure a common error distribution.

## 1 · Substrate

Use $(0,1,8)$, the shortest choice with three directions. At local count four the home knows $d=-a$ and $y$ from its earlier answers. Select signed port 1 on $dy=1$, otherwise signed port 7, with sign $d$. Under the intended weights this gives the maximum bias. In the calibrated arm replace the preparation by a fair sign at 1 on a fraction $p=1-r_*/r_{\max}$ of trials. This is the unique fraction for this dilution. The [test](test_hand.py) certifies the cut of 841053110433910668 among $2^{64}$ tickets by rational bounds. Rounding down changes the ideal bias by less than $2^{-64}$. The undiluted modular step is 0.77947, while the calibration targets 0.87973. The agreement in step size is built into the threshold.

### The rejected preparation

The [first experiment](hand_original.json) used the independent second question of the reversal calibration. Its sign mean was indeed $\mathbb E[dy]=s$. We incorrectly used that mean as a probability. The chance of agreement is $(1+s)/2$, about 0.862. The prepared mean then fails to stay fixed under the turn. At port 7 the two arms gave 0.50761 and 0.49377 against the intended 0.60000 and 0.57264. Both miss their original bounds. The [correction](RATE_CORRECTION.md) forces the other member of the pair 4, 5 for this comparison. Now $\mathbb E[dy]=g$ and the chance of agreement is $s$. The corrected experiments use new seeds.

## 2b · Shared predictions

At a fresh port $j$ drawn from 1, 7 and 0 the receiving peer reads sign $b$. The next peer reads $b'$ after applying the three changes to that question on the signed reset. Given the actual agreement probability $w$, predict

$$
\mathbb E[db]=(1-p)(wG_{1j}+(1-w)G_{7j}),\qquad
\mathbb E[bb']=c+(1-c) Z_{jj}.
$$

The second comparison cancels the last reset sign. Thus it can agree even if the preparation failed. At port 1 with $dy=1$, a negative $db$ is forbidden in the ordinary arm. It has probability $p/2$ in the calibrated arm.

| Preparation | Arm | Mean $db$ at 1, 7, 0 | Mean $bb'$ at 1, 7, 0 | Negative given agreement at 1 |
| --- | --- | --- | --- | ---: |
| Original | Ordinary | 0.92864, 0.50761, 0.43704 | 0.87512, 0.15430, −0.14691 | 0/2704 |
| Original | Calibrated | 0.88350, 0.49377, 0.42930 | 0.87657, 0.13157, −0.15034 | 54/2731 |
| Other question | Ordinary | 0.86001, 0.61706, 0.46010 | 0.89269, 0.18680, −0.18092 | 0/2343 |
| Other question | Calibrated | 0.82150, 0.57685, 0.41718 | 0.89315, 0.16117, −0.16442 | 47/2250 |

Each row covers 120 complete 80-home releases. Observers 0 and 79 agree on all openings. The independent audit reads the subsequent direct copies, reconstructs the decisions and checks all deliveries. The first release per row is unchanged under three orders. Use simultaneous 95 percent Hoeffding radii $\sqrt{2\log(1120)/N}$ for the 24 means and half that for the four fractions under independent ideal tickets conditional on the specified groups. All results agree with the formulas using the actual weights. The two corrected arms have overlapping intervals. The negative events exclude the ordinary arm's exact support even though the mean intervals overlap. The original 14 comparisons used 560 in place of 1120. The seeds define deterministic replays.

The [new books](hand.json) test the preparation and one turn on the calibrated detector. They do not establish that the law selects this mixture on its own or that the two instruments time the same physical interval. The turn is a change of question. There is no independent proper duration or mass here.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_balance.rate
python -B -m model.candidate_laws.janus_balance.hand
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_rate.py model/candidate_laws/janus_balance/test_hand.py
~~~
