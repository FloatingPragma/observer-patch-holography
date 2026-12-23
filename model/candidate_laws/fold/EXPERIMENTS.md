# What observers can read after the third answer

[Fold](README.md) · [Programmes and seeds](run.py) · [Records](records/results.json) · [Branch checks](test_fold.py) · [Quantum argument](QUANTUM.md)

## 2a and 2b · Prepare once, choose the final test

On the 20-home screen, homes 2 and 3 share address (6,0). Homes 3 and 8 share (6,3). On the 80-home screen the corresponding homes are 10, 13 and 33. Both authors sign each comparison with their calibrated columns. A home adds one entry on receipt. Finish delivery before the next issue. The settings are fixed by the controller and known to the experimenter. The network sends addressed readings. The registered setting in the archive is controller metadata.

Prepare directions $a,X,c$ at A, B and C. First ask $Z_AZ_B$ at (6,0). Then ask $X_BX_C$ and $Z_B$ at (6,3), with all three signs denoted $s,t,u$ in that order. A's first direction is consumed in the handoff. At the third addition the remaining two holders can still choose between two schedules.

* **Ordinary.** Ask a direction on the first output and one on the second. Include the sign corrections $(t,t,1)$ and $(1,su,su)$ on the respective axes. The common owner holds the first role. There is no simultaneous measurement at separated sites.
* **Joint.** Read the remaining direction at B along X and the one at C along Z. Each call consumes its own direction. Count the event that both signs are negative. The two calls have no preparation label and consult no earlier private effort.

To verify the second schedule, write $XX,YY,ZZ$ for the mean products of the corresponding ordinary readings. The [compressed relay](relay.py) retains $(a_x,s a_y,s a_z)$ and $c$. The [comparison table](play.py) gives $XX=a_x,\ ZZ=c_z,\ YY=-a_xc_z$ on the corrected output. Thus the two new signs have means $XX,ZZ$ and product mean $-YY$. They measure the two joint parities of the ordinary output. Their probability of both minus is

$$f=\frac{1-XX-YY-ZZ}{4}.$$

This equality holds on the registered product openings and their blind mixtures. It concerns the **joint distribution** of the last two answers. No claim about a further arbitrary measurement on consumed roles is needed.

## A control ordinary terminal readings cannot pass

Let $D_i^+$ and $D_i^-$ denote balanced pole pairs along axis $i$ with equal and opposite signs. A zero table has vanishing singles and all nine pair means. The panel names in the [record](records/results.json) identify mixtures of openings by their zero-based indices.

| Ordinary output table | Preparation before the handoff | Predicted both-minus rate |
|---|---|---:|
| Aligned | $a=X,c=Z$ | 0 |
| $D_X^r$ | $a=rX$, balance $c$ over either X or Z poles | $(1-r)/4$ |
| $D_Z^r$ | $c=rZ$, balance $a$ over either Z or X poles | $(1-r)/4$ |
| $D_Y^r$ | Balance $a=jX,c=-rjZ$ over signs $j$ | $(1-r)/4$ |
| Zero | Equal mixture of aligned, $D_X^-,D_Z^-,D_Y^+$ | 1/4 |
| Zero | Independent balanced signs on $(1,2,2)/3$ and $(2,1,-2)/3$ | 1/4 |

For one terminal product outcome with directions $d,e$ and signs $r,t$, the chance on $D_i^+$ is $(1+rt d_i e_i)/4$. On the zero table it is $1/4$. Since $|d_xe_x+d_ze_z|\le1$, the sum of its probabilities on $D_X^+$ and $D_Z^+$ is at least its probability on the zero table. The same inequality survives nonnegative scoring, randomization and a second direction selected by the first sign. The common three-sign prefix has uniform weight independently of the opening. A blind tester using only these ordinary terminal readings cannot reproduce zero on both controls and a quarter on the zero table.

[Exact checks](test_fold.py) compare the retained-direction implementation with the general comparison update on all positive branches of the nine ordinary axis pairs and the joint test for each of 16 distinct openings. In the general implementation the last two questions of the joint test are corrected XX and ZZ parities. The two zero mixtures agree in all fifteen moments even though the preparation averages of $a_x^2$ are $3/4$ and $1/9$. The equality follows from the conditional branch calculation. The seed counts alone do not establish it.

## 1 and 2a · Does the comparison preserve the sign?

Each screen has 136 five-addition trials. The 80-home run reverses service using the same proposal streams. The shared answers must match. Local delivery waves may differ.

| Programme | Trials per screen | Reading |
|---|---:|---|
| Joint test | 64 | Four trials per opening. Every sign predicted with certainty was recovered. |
| Ordinary X, Y and Z controls on the aligned preparation | 12 | Positive products for X and Z, negative for Y, four each. |
| Changed phase at the common holder | 4 | Reversing the two transverse coordinates after handoff makes all four Y products positive. |
| Three roles at (6,0) | 56 | Eight trials for each of seven final choices. |

For the three-role test, start three X poles. Ask ZZ on the first and middle roles and then on the middle and last. Correct the first and last charts by the respective answers. XXX gives eight positive products. YYX, YXY and XYY give 24 negative products. All eight ZZZ triples agree internally. Both tilted triple tests at $(3,\pm4,0)/5$ give eight negative products each. The [exact prediction](test_quantum.py) for either tilted mean is $-117/125$. Sixteen negative readings leave sampling uncertainty. Detuning to zero exposure suppresses all delivery in both programmes.

Each compressed archive stores trial type, opening or detector index, seed and five pages. Each page gives the address, controller question and one entry per home in numerical order. Each entry contains the arrival wave and both measured words in the common chart. The [reader](run.py) decodes without consulting private proposals and checks the uncompressed hashes on replay. The [architecture tests](test_architecture.py) separately check the common words and transported settings across refinements. A paired replay supplies no additional independent trials.
