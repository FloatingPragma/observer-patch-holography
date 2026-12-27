# Can two interior homes check the same three-contact prediction?

**Yes, and a programmed relay can pass the signal test with the wrong clock.** The two readers independently obtained −.4560 for a predicted −.4736. Cutting the link gave +.0132. Reusing the detector on a different joint preparation gave −.4942, although that preparation's own modular flow predicts **+.0257**.

[Plan](FOUR_PLAN.md) · [Derivation](FOUR_PROOF.md) · [Service](four.py) · [Readers](four_trial.py) · [Counts](four.json) · [Audit](four_replay.py) · [Tests](test_four.py)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This addresses OPH-04 and OPH-09. Both remain partial.

## 1 · What changed

The [shorter experiment](PATH.md) needed two different axes at a middle home. The [support bound](SUPPORT.md) rules out extending that generator with only two eigenvalues. Simply joining two earlier resets can make the joint reference singular. Weakening them independently can still leave a term acting on all four homes.

We worked back from one requirement on a symmetric path of three contacts. A transverse question at the near end should be able to acquire a component at the far end through adjacent terms alone. Requiring complete transfer at the earliest available parameter and choosing the smallest frequencies fixes the ratio of the two outer strengths to the middle one. The middle scale comes from the [pair](RING.md). The [derivation](FOUR_PROOF.md) specifies the family, the additional design choices and the two tests for a hidden four-home term.

The implementation uses only native input ports, the ordinary sign openings, a shared choice of reset rectangle at the middle and binary switches. The preparation probabilities and the sequence of questions are supplied. The receiver uses the corresponding change of question. No simulated trajectory or global time enters the estimate. The matrix calculation reconstructs the log of the reference from the actual preparation mixture. It is an independent calculation on the law.

## 2a · What the ordinary comparisons establish

In each path the endpoint homes read the signs on their axial ports. Each interior home makes its own sharp comparison on the chosen axis and sends the signed endpoint result it received to the other interior home. The public mask products fix the signs in the [scoring convention](FOUR_PLAN.md). $a,b,c$ are the three adjacent coefficients. The last two require all four reports.

| 80-home preparation | $a$ | $b$ | $c$ | $d$ | $e$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ordinary prediction | .3698 | .4045 | .3698 | .1459 | .0225 |
| Ordinary readings | .4136 | .4272 | .3617 | .1679 | .0494 |
| Tied readings | .3975 | .3926 | .3420 | .3914 | .0049 |

Tying the two private first-coordinate tickets changes only the predicted $d$, to .4000. Every proper subset has the same distribution of input comparisons. The simultaneous intervals for the four-home sign product at X are disjoint on 80 homes. They overlap on 20 homes. The quiet data alone do not resolve $e$ from zero.

**A check using the observed intervals.** Within the specified family a log made of adjacent terms requires $d=ac+be$. This is one of two conditions. Even taking the largest compatible $ac+be$ in the tied intervals leaves it more than .007 below the smallest allowed $d$ on 80 homes. This secondary check allows unequal outer coefficients. For ordinary, exact adjacency follows from the construction and the algebra. Finite agreement of the signs alone would not prove it.

## 2b · Record the far effect twice

The charts have five disjoint paths on 20 homes and eighteen on 80. For example, on the larger chart the path from receiver to sender is 5, 7, 4, 0. Homes 7 and 4 each compute the same scores using their own book and direct copies only. All other paths use the same procedure. The first and last homes on each chart agree on the opening list.

The two outer pairs open first and the inner pair opens next. At reply 2 the four homes read their quiet probes. At 3 the two interior homes send the signed axial reports. At 4 the near interior also sends the near parity. The 20-home books test the reference only. The 80-home books have room for two further probes with fresh mask signs on the four inputs. At replies 3 through 6, then 7 through 10, the sender answers first and the receiver answers last. The far interior reports the signed sender answer and its preparation sign to the near reader after the near decision. The near interior sends the final sign product to the far reader after its delivery. Both readers have the needed copies by the terminal receipt. These extra reports run through ordinary comparisons. No reader gets the private inputs or tickets.

The remote score $T$ multiplies the receiver's signed answer by the two interior preparation signs, the sender answer and the three mask parities. $W$ uses the sender's earlier preparation sign in place of its answer. If the detector ignores the unpredictable part of that answer and only has the earlier signs, $T-gW$ vanishes for independent tickets and $g=1/\sqrt5$.

| Preparation | Predicted by its own reference at one change | Recorded $T$ | Predicted by its own reference at two changes | Recorded $T$ |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | −.1118 | −.1099 | −.4736 | −.4560 |
| Tied, same instrument | +.0638 | −.1280 | +.0257 | −.4942 |
| Cut, same reference | −.1118 | +.0016 | −.4736 | +.0132 |

The [planned forecasts](FOUR_PLAN.md) concern what the **instrument** will report. Tied was predicted to keep the ordinary signal. Cut was predicted to give zero. The [reference predictions](FOUR_PROOF.md#2b--which-generator-could-explain-the-same-probe) for tied are a secondary comparison with its changed log. A relay that ignores that change reproduces the signal and fails the reference comparison.

At two changes, the ordinary interval for $T-gW$ lies inside $[-.452,-.275]$. Cut includes zero. At one change the ordinary interval still includes zero, reaching +.009 after outward rounding. This resolution leaves that comparison open.

**An extra turn.** The pair calibration allowed any additional whole turn. The four-home log has four eigenvalues $-2h,-h,h,2h$, with $h=\operatorname{atanh}g$. Consequently the first transverse component contains half angles. Adding one extra turn changes the first receiver sign product prediction from .3309 to .0691. The ordinary reading was .3436 with radius below .061. This secondary check excludes odd extra windings for this instrument. Even extra windings remain tied, and the second reading alone does not distinguish the two choices.

## Scope and replay

The simultaneous radius for 189 means is $\sqrt{2\log(7560)/N}$ at 95 percent coverage. The assumptions are independent ideal tickets across disjoint paths and releases, including the stated sharing within each path. The earlier preparation signs for a fresh probe are fair because each new orientation is independent. Within one mean the same settings apply to each path. Dependence between different scores on the same book does not enter the union bound. There are 180 quiet comparisons per axis and arm on 20 homes, 1,620 on 80 and 4,860 fresh comparisons per setting and arm on 80. All planned intervals include their predictions. The additional checks use the same simultaneous intervals.

The result is a calibrated implementation of **one transported question**. Directly programming the right detector is a real alternative. The service has not been shown to generate the same response autonomously as the reference changes. The path length counts contacts. Neither this count nor the modular parameter supplies a proper duration. Field dynamics over the whole sphere, gravity and rest mass remain open.

The [receipt](four.json) lists preparations, native atlas hashes, concatenated book digests and negative then positive counts in plan order. The first seed of each block gives identical books under all three orders. The audit reconstructs each reply from Cartesian projections, separate threshold checks and the original port tables. It checks every delivery. The matrix tests compare the entire signed detector operator against conjugation on all eight parities.

~~~sh
python -B -m model.candidate_laws.janus_balance.four_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_four.py
~~~
