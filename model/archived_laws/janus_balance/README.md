# Janus Balance

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

Can a home recover a question it never asked? If the same preparation can be repeated, **any three of six sharp comparisons predict the other three**. They also predict a joint experiment that [Janus cannot offer](../janus/MEASUREMENTS.md#two-events-without-a-common-refinement). This recovers probabilities across many replies. A missing individual answer stays missing.

Janus Balance is a separate experimental law. It changes how a private comparison selects the answer. It builds on Janus, the current reference candidate. The reference implementation is unchanged. The final law remains open.

[Plan](PLAN.md) · [Derivation](DERIVATION.md) · [Scorecard](SCORECARD.md) · [Two detector clocks](CLOCK.md) · [Run the tests](#replay)

**How far does a change of question reach?** The [two-contact test](PATH.md) predicts an endpoint score of −.5236. The 80-home result was −.5215, falling to +.0020 when the middle home ignored the sender. The [spectral bound](SUPPORT.md) explains why that generator cannot extend unchanged to three contacts. The [pair calibration](RING.md) and its [controls](CONTACT.md) distinguish the measured response from a claim of free evolution.

A [two-input detector](JOINT.md) uses at most three private signs to answer one joint question. One sign from each port cannot match this response. The two directions supplied after the answer can repeat the label with probability at most one half. A [retained turn](RELATION.md) lets the home repeat a label, change the joint question and predict two later sharp signs. A [grouped question](GROUP.md) tests whether the home can retain the distinction that the peer never asked it to report.

The [four-home comparison](FOUR.md) uses the same calibration on three contacts with a [different generator](FOUR_PROOF.md). The remote score was −.4560 against a forecast of −.4736. A control kept the signal with a different joint reference whose own prediction had the opposite sign. The joint record detects that failure even though the separate readings cannot.

The [three-neighbour test](TRIVALENT.md) rules out putting the same log coefficient on all contacts at once with orthogonal axes and one local response vector per home. Even arbitrary correlations between the private inputs leave the predicted agreement too low.

The [five-home comparison](FIVE.md) prepares four equal contact terms by sending two reports before the probes. The [memory bound](MEMORY.md) explains why independent contact sources alone must fail here, even with arbitrarily many private alternatives.

The [arithmetic test](RATES.md) shows where an exact five-home preparation needs more than ordinary sharp signs. Changing the contact strengths allows an explicit construction from the private pole draw and fair choices.

The [joint step test](JOINT_STEP.md) asks both neighbours to choose their settings after the preparation. A single port pair separates the coherent prediction from independent responses once the three axial comparisons are fixed.

The [conditional test](STEERING.md) starts with three actual comparisons and checks whether the missing probability could follow both the local answer table and the conditional single-home rule. The bounds separate on 80 homes.

The [return test](RETURN.md) distinguishes two explanations of the same sequence of signs. A single fixed bias can account for the proposed sign sequence at every length. A return based only on that bias fails on the 80-home books. The proposed extension needs a growing memory for exact returns.

The [fresh test](FRESH.md) passes on the original axis and fails on a face of three directions. The two measured parameters lie in a range where [one fixed boost](CONE.md) and the proper turns would select a round cone. The ordinary signed reset cannot supply that action.

The [alternating variant](alternating/README.md) changes the memory on a matched contact. Its fresh face score exceeds the reset bound. The two directions need different updates to preserve the specified comparisons on a qubit. A static choice of orientation for each home [fails on the pentagons](alternating/PROOF.md).

In [two local return sequences](alternating/ECHO.md), changing which native directions are compared gives two incommensurate angles. Fewer than one in a hundred starts survives two cycles. A [recovery bound](alternating/RECOVERY.md) limits what three parallel comparisons can protect.

A [different choice of reports](alternating/WAIT.md) retains every contact. Two terminal answers per contact recover a distribution of shared advances, with an exact limit on how many count classes they can distinguish.

Can the same contact record both the weak sign and the clock flag before the partner asks? A [late choice](alternating/FORK.md) rules out that shortcut at full strength. With one bounded response the best simultaneous strengths lie on a circle. The [joint rule](alternating/fork.py) reaches it.

On [all three gateways](alternating/ROUTED.md) a full report gives an [average active count](alternating/STOP.md) under a choice of when to ask. [Sharing a pulse](alternating/PAIRED.md) preserves two comparisons across sharp resets and changes fresh joint readings through the choice of questions.

A [measured source](alternating/DRIVEN.md) can change a later reply at a fixed port. On new bookings the [closed loops](alternating/FRAMES.md) exclude a calibrated family of separate frames at the sending and receiving homes. A detector calibrated separately per contact gives identical probabilities.

## 1 · What changes at the home

A peer asks a question. Inside the home a private draw chooses one of six axes and assigns one outlet for each sign. The home compares its retained direction once with that axis. It uses the matching outlet, reports two signs on the selected port and receives their product from the peer. Neither the unselected label nor the private axis travels. The home keeps the signed port as its next input. Its journal retains every earlier answer.

A sharp request $(q,+1)$ has exactly the original Janus two-sign probabilities. Request $(0,-1)$ selects a registered menu. Its second sign encodes the selected outlet. The default has three possible tags, $(0,+1),(2,+1),(0,-1)$. Their meanings depend on the registered setting, which the observers must know. The [compiler](menu.py) checks total load, signed balance, available probability on each side and the conditions for repeated changes. It never consults the incoming direction. The [service](law.py) uses the native Janus pulse channel, with home addresses supplied by the envelope.

Each home starts with one reply. For every later local count it receives the previous replies of its three neighbours and forwards newly learned opening reports by origin. Every new copy must match. The [scheduler](../janus_exchange/law.py) stops asking questions after coverage and makes a final delivery. By induction the new origins at count $r$ are exactly the homes at graph distance $r$. Every shortest path supplies a copy and no shorter path can do so. The common last distances are 5 on the 20 home screen and 11 on the 80 home screen. A least advanced unfinished home can always proceed. Each step commits one of a bounded number of pages, so the order of eligible homes cannot change the books. The last delivery contains no question. These counts give no independent duration.

## 2a · Work backwards from a lost detector

First suppose a sharp detector disappears. For every mixture of the twelve preparations its distribution should be recoverable from the other five. Under the Janus pole symmetry this alone selects the chance of using the requested axis, $(\sqrt5-1)/4$. Uniform poles fail. The [proof](DERIVATION.md) exhibits two preparations with identical distributions at the five surviving detectors and opposite missing contrasts for every other choice of weights.

Next require a change of setting for each native axis. A fair mixture of the original and changed settings must reproduce the grouped answers obtained by asking a sharp question first. This must remain possible after every finite succession of changes. Together with the sharp reset this forces the qubit probability bound on an arbitrary table of responses. A single private switch can realize every allowed three-way question in the ideal real setting. These two requirements are proposed design constraints. The law implements them. Their necessity for OPH remains open.

In particular let $P_q$ denote the positive sharp answer at port $q$. Original Janus needs to choose each of two distinct first axes with probability at least $5/8$ to give $5P_0/8$ and $5P_2/8$ disjointly. Balance asks one question with those two outlets and a remainder. A preliminary sharp reply would destroy this option.

For input $p$ the [exact enumeration](proof.json) of both privately selected alternatives gives the three probabilities

$$
A=5(1+p\cdot u_0)/16,\qquad
B=5(1+p\cdot u_2)/16,\qquad
1-A-B .
$$

Here $u_q$ denotes the direction at port $q$. Each first sign carries half of its outlet probability. On input 0 the three values are $5/8,(5-\sqrt5)/16,(1+\sqrt5)/16$. Subsequent answers use the reset so reveal no further information about this input once the first reply is known.

**Control for information leakage.** An equal mixture of the five neighbours of port 0 and a mixture of its two poles with positive fraction $(1+1/\sqrt5)/2$ give exactly the same outlet probabilities and sublabels. If a reader also learns the private axis, the joint event “axis 0 and second outlet” has probabilities zero and $(3-\sqrt5)/32$. The difference would falsify the proposed equivalence. Keeping the switch private is essential.

## 2b · What the homes actually received

All runs use the complete Janus Balance law on native OPH screens. These are new local books. No Collider or Universes archive is attributed to this law. The records contain ordinary commitments and deliveries. An [independent reader](audit.py) reconstructs the shells, tests a second ticket algorithm using signed integer comparisons and recomputes each reply directly from membership in the neighbour ring. It shares the compiled settings and atlas. [Exact tests](test_balance.py) separately sum the original Janus pole probabilities for all 144 sharp input and request pairs. No seed, private draw, initial direction or scheduler position enters the erasure decoder.

**Joint detector.** In [576 books](trial.json) home 0 collects every opening report and the service peer witnesses each one. Count each author once. The columns count outlets in the order above. The last two columns compare individual probabilities over all twelve input directions.

| Level | Replies per input | First | Second | Remainder | Worst error | Simultaneous radius |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 640 | 2,374 | 2,428 | 2,878 | 0.04688 | 0.07889 |
| 1 | 1,280 | 4,875 | 4,883 | 5,602 | 0.03594 | 0.05579 |

**Changed detector.** In [1,152 other books](compare.json) use axes $(0,4,8,1,5,9,0)$ and change once more about 4. Compare the equally weighted settings with a sharp question at 4 followed by the detector with the seven changes already compiled. Every intervening reply stays on the page. The grouped discrepancy peaks at 0.04297, below the simultaneous radius 0.09232. Three alternative tables fail after one change. The required probabilities would be $2$, $(5+\sqrt5)/5$ and $(15+3\sqrt5)/20$ respectively. The third is a feasible switch on the fixed chart.

**Erasure test.** Homes 0 and 13 agree on all first reports in [896 books](erasure.json) and a [second set of 896](strong.json). Each detector gets 1,280 fresh openings per batch. The [reader](decode.py) sees only detector totals. For each of twenty triples, predict three held sharp contrasts (mean sign products) and the three joint probabilities. Repeat with each choice of five. Compare matched data and deliberately use the second preparation for the held answers. The last column counts sets of surviving detectors for which some prediction rejects the swap.

| Preparation groups | Surviving settings | Worst matched contrast error | Worst matched outlet error | Swaps rejected |
|---|---:|---:|---:|---:|
| 5, 5, 5, 5 | 3 | 0.06743 | 0.03679 | 0 of 20 |
| 5, 5, 5, 5 | 5 | 0.03338 | 0.02846 | 0 of 6 |
| 17, 1, 1, 1 | 3 | 0.14095 | 0.06094 | 20 of 20 |
| 17, 1, 1, 1 | 5 | 0.08134 | 0.03711 | 6 of 6 |

The initial control could not distinguish the swapped preparations at this resolution. The [second plan](PLAN.md#discriminating-control-after-the-initial-erasure-trial) retained the sample size, changed the proportions and used fresh tickets. All matched predictions passed. All swapped predictions in the stronger control failed. The triples and groups of five reuse data and are dependent.

A second control overwrites the first contrast by $-1$ after delivery. Delete each possible bad coordinate in turn and check the relations among the other five. Only the actual damaged position survives in both original batches and the first stronger batch. In the last batch the original reading was $-990/1280$. All six candidates survive. The undamaged records also allow every position. The exact code corrects one wrong **probability**. Sample noise can hide an error.

**Resolution.** Each campaign uses its own simultaneous 95 percent bound under independent ideal ticket draws with the listed preparations fixed. For the joint detector use $\sqrt{\log(144/0.05)/(2n)}$ for 72 frequencies. The changed detector has 36 differences with radius $\sqrt{(1/1280+1/640)\log(72/0.05)/2}$. Each erasure campaign bounds eighteen frequencies by $\epsilon=\sqrt{\log(36/0.05)/2560}$. A contrast has twice this radius. Propagate absolute coefficients through each linear reconstruction and add the held radius. The largest triple bounds are 0.53089 on contrasts and 0.21660 on joint frequencies. These are sampling bounds, conditional on the preparation and apparatus. There is no test here of a physical random source.

A [weighted residual analysis](RESIDUALS.md) resolves the initial swap
for 9 of 20 triples and 3 of 6 groups of five through sharp contrasts.
All matched residuals pass in both archived campaigns.

## Can the detectors agree while using different counts?

[Two words of the same changes](CLOCK.md) give two oscillating responses to negative decisions arriving from a neighbour. Their frequency ratio is irrational. From fresh replies the source can recover the distribution of its decision counts under a common count assumption. Even all mixed comparisons admit an alternative with differing counts on $569/2625$ of trials. A separate comparison at equal frequency rejects that alternative. Stretching the waits leaves both tests unchanged.

[The two-question witness](MODULAR.md) separates a change of detector axis from fewer triggering events. The invariant part of a measured question supplies a full-rank reference with a calculable modular step. [Three marked round trips](RELAY.md) test affine clock transfer and recover a deliberate wait at the relay. The rest of the delivery still combines travel and processing. A [reversal](REVERSAL.md) excludes every joint reference with two unbiased ends in the tested two-qubit description. Keeping one sign gives a compatible reference after pooling the reset label. [Retaining the label](TAG.md) breaks stationarity. Reusing an existing private comparison restores it on the second input. The [bias bound](RATE.md) excludes a common principal step for the original two hands with ordinary resets. A shorter second hand allows a calibrated step. The physical clock of an observer remains open.

The [joint test](PAIR.md) uses existing opening comparisons to prepare two hands at once. A three-pair control has identical single-hand responses but fails a held-out comparison of their product. Four direction pairs suffice for the undiluted stationary reference. Its principal rates still disagree. [Exhausting the opening choices](ROUTING.md) rules out exact agreement at the first principal step for both shortest second hands.

The [agreement clock](ODDS.md) keeps the independent reset and changes how questions move. Two neighbours record the same advances. A calibration on ordinary signs and the first hand predicts the other hand after a change of preparation. The linear rival misses the reserved reading. The supplied event rule leaves the duration of a silent wait unknown.

A [second direction](QUADRATURE.md) distinguishes a reversed hand that gives exactly the same public records in distribution on the original questions. Both directions together bound half-step errors under a common elapsed parameter on a fixed range.

For [two homes with flat local references](CONTACT.md), fully recording messages between independent private sources obstructs a joint modular interaction. Sharing one orientation overcomes that restriction. The interval for one native turn then fails to transfer across preparations.

A [five-place ring](RING.md) gives one interval across an entire family of recorded comparisons on the same opening. Both neighbours distinguish all five positions. The journal also distinguishes two references that the ring cannot tell apart.

The [two-contact experiment](PATH.md) uses the same interval on a middle home with two different comparison axes. A sum of commuting contact terms cannot produce this response. The near end depends on the far answer by the predicted amount under the stated sequence of probes. Free propagation is still open.

## Can the same correction carry an unknown input?

[Choosing a question after transfer](TRANSFER.md) exposes the limit of preserving a classical message. For a fresh qubit prepared from such a message under the stated assumptions, the sharp sign score is at most two thirds. Repeating the original question or exposing the preparation can give a perfect score. Both controls do so on the same screen.

## What remains open

The [proof](DERIVATION.md#2b--the-event-algebra-on-a-fresh-input) addresses equal effects and disjoint events on one fresh input. The original menus use rational combinations of one and $\sqrt5$. The [agreement clock](ODDS.md) additionally uses certified interval comparisons. Extending the probability functional to real settings does not construct an arbitrary real detector. The joint question resets its input. It leaves no evidence of coherent memory in a degenerate outcome. A classical private comparison reproduces these experiments. Demonstrate how the apparatus, the reference and the two operational requirements follow from the repair itself. Test which comparisons are possible on composite inputs. Proper time, spatial depth, gravity, particle identity and rest energy remain open.

## Replay

From the repository root in the model environment run

```sh
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_balance
```

The tests regenerate five initial receipts, [two detector comparisons](CLOCK.md), [the modular witness](MODULAR.md), [two sets of relay books](RELAY.md), [the transfer comparison](TRANSFER.md), [the joint reply](JOINT.md) and [the retained turn](RELATION.md). They also replay [the grouped comparison](GROUP.md) from [six calibrations](SIX.md) and check [the order of the clock changes](REVERSAL.md). The [pair](PAIR.md), [agreement](ODDS.md), [orientation](QUADRATURE.md), [contact](CONTACT.md), [ring](RING.md) and [path](PATH.md) experiments include their own receipts and controls. The exact receipt writes $(a+b\sqrt5)/d$ as $[a,b,d]$. The four initial book receipts include the native atlas SHA-256, first seed, block length and SHA-256 of the concatenated binary book digests in seed order. The [preparations](PLAN.md), [requests and seed order](erasure.py), [complete service](law.py) and [book digest](../janus_exchange/audit.py) specify the replay. The group sizes in the erasure runs apply to ports $(0,4,8,2)$ and $(3,7,11,1)$, independently shuffled per book. All observations refer to this experimental law.
