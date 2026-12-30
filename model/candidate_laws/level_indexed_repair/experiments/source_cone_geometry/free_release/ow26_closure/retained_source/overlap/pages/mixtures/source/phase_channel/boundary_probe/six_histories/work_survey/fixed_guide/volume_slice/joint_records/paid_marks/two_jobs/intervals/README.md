# Which records measure the two-writer source?

On Z’s twentieth receipt, the first question is simple: **has Z already sent a payment to its acknowledger?** On both archived Level 202 collars, Z has done so if both writers reported zero. This gives a finite work calibration of their source across repeated preparations. A separate reconstruction of the earlier causal order identifies precisely which comparisons carry each writer’s bit. Both analyses are retrospective replays of the [original two-job specimens and controls](../README.md).

## A payment counted on Z’s own clock

Count Z’s outgoing payments from its receipt 17 through its receipt 20 during the funded relay. Every counted payment has a matching arrival at the acknowledger …59364103. The amounts below use preparation order 00, 01, 10, 11. Early (E) or late (L) refers to the original timing of each donor’s job.

| Jobs | Paid work on Z’s fixed window | Mean work for the symmetric preparations |
|---|---|---|
| EE | 1, 0, 0, 0 | t/2 |
| EL | 1, 1, 0, 0 | 1/2 |
| LE | 1, 0, 1, 0 | 1/2 |
| LL | 1, 1, 1, 1 | 1 |

Here the preparations 00 and 11 each have supplied probability t/2, and 01 and 10 each have probability (1−t)/2. Each input bit has the same fair marginal for every t. On EE, Z receives two distinct input payments on 00, sends to the acknowledger, then receives its return as the third new receipt. Other inputs deliver another payment to Z before its outgoing acknowledgement. By the end of each completed comparison, Z has sent exactly one payment in all four cases. At all 15 complete preparation stages and at the end of each of the two relay stages, the four-input mixed contrast of every station’s count of any given journal byte is zero. Checking each station’s actual outgoing work through each common *local receipt index* during the relay singles out the third new receipt at Z as the only counter with a nonzero contrast on EE.

**What Z can infer.** Before the paid relay, the entire joint compact journal on EE distinguishes the four input pairs. Each writer’s own journal distinguishes precisely its one bit. Thus the joint entropy of the earlier records is \(S=\ln 2+h(t)\) nats, where \(h(t)=-t\ln t-(1-t)\ln(1-t)\). The later work sample has mean \(\bar W=t/2\), so \(S=\ln 2+h(2\bar W)\). At \(\bar W=1/8\), the local slope is \(2\ln 3\) nats per mean payment. The two preparations with \(t=1/4\) and \(t=3/4\) have the same entropy and different mean work. Z is reading how soon its supplied communication circuit pays. A single trial gives one binary outcome. The calibration applies to the specified repeated preparation and window.

## Which causal comparisons carry the distinction?

Before Z requests the two bits, match a journal endpoint across specimens by observer, door, issue or receipt, and occurrence on that door. All matched stamps agree. Keep an issue and its arrival distinct. Each observer orders its own entries, and a matched issue precedes its arrival. The transitive closure gives 2,681 aligned endpoints on width 3 and 3,176 on width 5 after the common priming and through the survey branch at Z’s receipt 17.

On EE, flipping either input changes **nine** ordered comparisons among these endpoints. Each change involves one of six endpoints on that writer’s side. The six left endpoints and the six right endpoints are disjoint. Every left endpoint is incomparable with every right endpoint in all four histories. On EL and LE only the early side changes; on LL all four orders agree.

This gives an exclusion for any *fixed* sum of strict-chain indicators with weights held across inputs. A proposed chain touching both six-event sets is absent in all four histories. Otherwise its presence can only depend on one input, since the other input changes comparisons solely within its own set. Every such count has zero mixed contrast and the same mean as t varies. The result covers every fixed pair of endpoints’ strict interval cardinality, since each interior event contributes one three-event chain through those endpoints. It covers counts of ordered pairs inside that interval by the same argument, using four-event chains.

Two separate windows can nevertheless discriminate jointly. At each writer compare a window between its named receipts on the original journal. Count strict interior endpoints, then count ordered pairs of distinct interior endpoints.

| Window, measured from the primed opening | Interior endpoints on every input | Ordered interior pairs |
|---|---:|---:|
| Writer 25, receipt 1 through 8 | 75 | 2,262 + reported left bit |
| Writer …39576089, receipt 1 through 11 | 235 | 21,534 + reported right bit |

Both collars and all four schedules give these counts. There is also a cross-station test. At each writer, its second donor receipt precedes the first arrival from that writer at downstream observer 12 (left) or …39576076 (right) exactly for reported bit 1. For bit 0 these two endpoints are incomparable. Counting agreement of the two window increments on EE gives t. This nonlinear comparison uses information from both regions. It can be recovered from the archived journals; the original apparatus actually communicated the local bits by payments.

### Measuring the entropy when the individual writers have different odds

Z can use the three timing settings on restored copies. Let B, L and R be Z’s mean number of outgoing payments by receipt 20 with both jobs early, only the left early, or only the right early. With both jobs late, the mean is one. The four outcome probabilities in order are B, L−B, R−B and 1−L−R+B. These three readings suffice for arbitrary input weights. Omitting any one leaves a pair of distributions indistinguishable on the remaining settings.

We replayed the four measured responses with the counted preparations in the wide collar’s earlier driver window (grants 49–72). The ordinary driver gives total bills 1, 3 and 4 over eight comparisons, reconstructing counts (1,2,3,2) and joint journal entropy 1.32089 nats. The early driver gives 2, 5 and 3 over nine, reconstructing (2,3,1,3) and 1.31078 nats. The driver and the measured Z specimens were separate runs. This is a retrospective reconstruction from the observed four-outcome frequencies and the four actual instrument responses. No independent repetition of these weighted series is claimed.

At a strictly positive distribution, increasing B with L and R held fixed gives entropy slope ln[(p01 p10)/(p00 p11)] per mean payment. The two measured working points give **+ln 3** and **−ln 2**. The sign reversal rules out one universally positive entropy gain per payment across these preparations. Z can determine the classical joint journal entropy. A modular period on a larger observer algebra would require a phase-sensitive measurement on these same alternatives. [Three work settings, control and exact inversion](work_entropy.py) · [Native driver windows](../../../README.md)

**A concrete modular-clock test.** For a supplied coherent four-outcome algebra and diagonal faithful reference with these frequencies, the operator taking 10 to 00 acquires the phase exp[i s ln(p00/p10)] at modular parameter s. The predicted signed frequencies are −ln 3 on the ordinary window and +ln 2 on the early one. Z would need a common phase reference and two quadratures of a coherent comparison of these alternatives at known local tick separations. Its present bills are unchanged if a small off-diagonal entry is added between 00 and 10 to the same density matrix. Positivity allows every magnitude below √(p00 p10). Those alternative states have different spectra. Thus a calibrated journal entropy and a measurable modular clock frequency impose distinct experimental requirements. [Finite spectral test](https://github.com/FloatingPragma/observer-patch-holography/blob/4a5a5e8e94ca93bffc1300c6eafd0cb126f54260/Lean/QFT/ModularClockComparison.lean#L54)

**OW-19.** These measurements calibrate a source in nats per mean paid action on one controlled family. The interval sizes here count journal events. Treating their pair counts as proper boundary area, or Z’s funded payment as active gravitational mass, would add physical assumptions. The remaining test is an independently calibrated area change at matched proper volume and matched ordinary stress, followed by an unfitted prediction of the excess inferred from motion and light on the same source. [Finite implication and hypotheses](../../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

Run `python3 -ISB read.py` here to check the [signed archive](../jobs.json.gz). The reader reconstructs all four labelled orders on each schedule and both collars without a new settlement.
