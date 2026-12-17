# One observer's angular survey and a test of the static clock

[Summary](README.md) · [Plan](PLAN.md) · [Analyzer](sky.py) · [Opening and counts](sky.json) · [Available directions](directions.md) · [Stationarity](STATIONARITY.md)

## 2a · Which records cross the cut?

Use [the reciprocal seam law](../../../../../SPEC.md#release-and-detection) in [Holographic World](../../../../../openwave/world/README.md). Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [111-home extract](../returns/sites.json) has SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. The sites, their links, fields and one outcome are archived. Every trial below is a new simulated continuation or a calculation for such trials.

Match [fork 204](../../../../../openwave/world/FORK.md). Add 1600534000 to each home in the table.

| Home in path order | D | B | A | C | H | J |
|---|---:|---:|---:|---:|---:|---:|
| Suffix | 782 | 777 | 730 | 731 | 728 | 776 |
| Rank to next | 28 | 27 | 31 | 19 | 20 | |
| Oriented field to next | 0 | 0 | 0 | 0 | 1 | |

Observer 0 (1597151118), 1597151106, 1597151119, 1597151113, 1565594273, 1565594284 and 1565594275 can each distinguish these six names by their own matched opening record and projection, in each of four charts. [Registration](sky.py) checks all 28 comparisons. Event identification does not calibrate any distances. No version counter or projection coordinate serves as elapsed time.

Use the [matched primary](../journey/README.md) with one neutral and five vacancies. D holds the archived terminal neutral. On repeated matched preparations write $q=\Pr(AC)$ and $p=1-q=\Pr(BD)$. Within each arm the endpoints are fair. Use the incoming arm report before discriminating the endpoint. The ordinary reference has $q=1/2$. Different values of $q$ are supplied changes of the proportions of matched trials. This moves the probability of the same stock. There is no observation of added mass in this step.

A single isolated encounter on the neutral sector acts, up to a common phase, by
$$
 U=((1-i)I+(1+i)S)/2,\quad U^2=S,\quad U^{-1}=U^3
$$
with $S$ the exchange of the two positions. In particular the field on HJ contributes the same phase to every alternative. The test exponentiates the registered generators. Complete exchanges route A,C to D,B, H,J to A,C and the two original inside alternatives to H,J. A and C can use the two empty helpers H,J, and after transfer D and B can use A,C. An incoming BD trial gives a blank at this detector. All blanks are counted.

The terminal detectors are paired position bins. Z reads the original pair. Y uses three contacts on the pair before reading. For X, interleave a helper with each alternative, split both, exchange the helper paths and undo the splits. The symmetric and antisymmetric inputs end in disjoint bins. Both sides give the same two projectors $(I\pm\sigma_i)/2$ on each axis to $10^{-12}$ in the native calculation. A sharp intervening position record kills the two transverse responses. [Four sites suffice and three fail](directions.md) for the full unmarked positional analyzer. Arbitrarily accurate directions follow from finite words. Preparation may need heralds and retries, including success $1/2$ for the X preparation. Costs are separate from the ensuing detector counts. The denominator is a completed preparation protocol on a primary trial, retaining every BD blank.

## 2b · From the three recorded means to a ball

Let $u$ be the three conditional signed means measured on separate copies. In the calibrated family $r=|u|<1$, a setting $n$ of unit length gives the three outcomes
$$
 1-q,\qquad q(1+n\cdot u)/2,\qquad q(1-n\cdot u)/2.
$$
This preserves the distinguishable qubit statistics across the cut. The [spare-stock experiment](../ports/README.md) shows why it is important to name the sender and the allowed supplies. The result is local. It does not identify all surface histories with all bulk observables.

Choose a length $L$ per unit statistical distance, common to all trials. In a survey at fixed $q$, compare settings by their maximum directional Fisher information per primary. For displacement $v$, put $M=I-uu^\top$. Then
$$
 \frac{d\ell^2(v)}{L^2}
 =q\sup_n\frac{(n\cdot v)^2}{n^\top M n}
 =q\,v^\top M^{-1}v
 =q\left(|v|^2+\frac{(u\cdot v)^2}{1-r^2}\right).
$$
Cauchy–Schwarz applied to $M^{1/2}n$ and $M^{-1/2}v$ proves the bound. Take $n$ parallel to $M^{-1}v$ in closure. Different displacements can require different experiments. No simultaneous measurement of three incompatible signs is assumed.

Put $a=L\sqrt q$, $r=\sin\chi$. The distance from the centre is $a\chi$, with two angles given by $u/r$. The measured transverse metric and the radial prediction are
$$
 d\ell^2=a^2(d\chi^2+\sin^2\chi\,d\Omega^2),\quad
 A=4\pi a^2 r^2,\quad
 V=2\pi a^3(\chi-\sin\chi\cos\chi).
$$
The two transverse probes at a polar preparation determine the area factor. The longitudinal probe has information $q/(1-r^2)$ and checks the radial metric. In [the initial survey](sky.json) $r=0.6$ is a prepared probability contrast. It is not an exact finite signed echo word. The [three matched surveys](balls.json) use attainable words. A sphere here consists of matched polar measurements at fixed contrast in every direction in closure. Smoothness and angles describe the space of distinguishable preparations. They do not by themselves assign locations to material probes.

**Controls.** Dropping all failed inputs replaces the transverse factor $q$ by 1. Hiding each blank in a fair binary answer replaces it by $q^2$ at the pole. Neither convention makes the same prediction for a redistribution between arms. These are different observable records. Physical use of the area requires an independent argument for which records and which length standard are common to clocks, signals and matter.

## Two independent readings of the proposed radial coordinate

For two interior settings $u,v$ at the same incidence $q$, compare the largest and smallest likelihood ratios of the sign outcomes over all directions. A blank gives ratio one. Extremizing $(1+n\cdot u)/(1+n\cdot v)$ gives
$$
 (1-\lambda)^2=|u-\lambda v|^2,\qquad
 D=\tfrac12\ln(\lambda_+/\lambda_-),\qquad
 \cosh D=\frac{1-u\cdot v}{\sqrt{(1-u^2)(1-v^2)}} .
$$
Here $u^2=u\cdot u$. The equation follows by tangency of $n\cdot(u-\lambda v)=\lambda-1$ to the unit sphere. At the centre $D=y=\operatorname{atanh} r$. Expansion of the distance, or the hyperboloid $(1,u)/\sqrt{1-u^2}$, gives $dy^2+\sinh^2 y\,d\Omega^2$. This is the [projective distance](https://arxiv.org/abs/1102.5170) with a factor of one half. The [conformal relation of the two statistical metrics](https://doi.org/10.3390/quantum8030068) has a separate measurement interpretation here.

* D can [recover $y$ by first delivery](../skyflight/README.md). Release one neutral, return it to its launch on a miss, tick on record highs of fresh independent marks. If the success probability per round is $h$, the expected number of ticks is $\sum_{j\ge1}(1-h)^j/j=-\ln h$. Half the difference between complementary apertures gives $y$. Both admit a first-round return. The measured delay includes retries.
* A and C can [write a clock](../skytime/README.md). For each admitted sign, a sharp read then one AC turn gives an independent fair second sign. Pair admitted records. Tick and reset when the two first signs disagree or the running second tallies meet. The disagreement probability is $d=(1-r^2)/2$. The fair difference walk avoids its first return through $j$ pairs with probability $\binom{2j}j/4^j$. The mean interval is $\sum_{j\ge0}(1-d)^j\binom{2j}j/4^j=1/\sqrt d$. The long-record rate per primary is $\nu=q\sqrt{1-r^2}/(2\sqrt2)$. Relative to the centre at the same $q$ the rate is $N=\operatorname{sech} y$. The [unfiltered oscillation](../redshift/README.md) instead takes four contacts everywhere on its tested domain.

A new independent check uses only clock ticks and a separate [unconditional letter return](../echoport/README.md) of frequency $b$. The radial model predicts
$$
 b=q-8\nu^2/q,\qquad q=\tfrac12\left(b+\sqrt{b^2+32\nu^2}\right).
$$
[Clock and return counts](report.json) infer $q=0.853724,0.500204,0.334728$ with the primary arm tally withheld from the inversion. Compare $0.853043,0.500000,0.334996$ supplied to the three experiments. This is a simulation consistency check for the apparatus. The probabilities share a preparation.

## The static interpretation and its limits

Assume the measured space is a static proper spatial slice, the log comparison is the optical distance in units $a$ and the paired clock supplies the lapse relative to a central clock $t$ in length units. There is no shift in this hypothesis. The three agree exactly since
$$
 d\ell^2=a^2 N^2(dy^2+\sinh^2 y\,d\Omega^2),\qquad
 ds^2=-(1-r^2)dt^2+a^2\left(\frac{dr^2}{1-r^2}+r^2d\Omega^2\right).
$$
Indeed $(aN\sinh(t/a),\,a u,\,aN\cosh(t/a))$ lies on the radius-$a$ hyperboloid in signature $(-++++)$. Its induced metric is the displayed one. This proves the static de Sitter form on $r<1$ for those calibrations. See [Gibbons and Warnick, `2.1](https://arxiv.org/abs/0809.1571) for the optical interpretation. An outward radial light front under these assumptions has $r=\tanh(\Delta t/a)$. It surveys a growing domain with a bounded areal radius. No acceleration of distances between bodies has been measured.

**What could falsify the identification?** Compare the same two events with independent photon arrivals, a stationary clock and freely carried rulers. At two radii the physical lapse ratio must equal the paired rates normalized at their centres. The light travel interval in that clock must equal the optical difference with the same length standard. Reprogramming the tick or retry rule cannot change the independent readings. A stationary clock running during failed trials and a clock restarted at the start of each detection are different instruments. A common causal order alone cannot decide between them. The local statistical calculation establishes no global gluing, physical light cone, dynamical 3+1D field or cosmological expansion.

### Running the clock through successive detections

A [same-clock test](../skyflight/SHARED.md) dates every arrival on D's unreset paired record. Mean intervals for the two polarities in central interval units are $e^{-y}$ and $e^y$. Their half-log ratio recovers $y$, while the half-difference is $\sinh y$. No constant gain can identify this difference with radial optical length over the held settings. A [subdivided comparison](../skyflight/SUBDIVIDE.md) recovers the latter in a limit by mixing neighboring polar preparations and keeping relative signs. This includes a supplied service of repeated preparations. It still does not measure photon transit between worldlines. These controls prevent the inference that every working observer clock has already selected the static optical metric.
