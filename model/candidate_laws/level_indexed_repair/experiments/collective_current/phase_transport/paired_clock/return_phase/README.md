# Two early readings predict a returning signal and a second rhythm

**Level-indexed repair v0.1 · 2a and 2b.** On a prepared Level 202 patch, observer 65180 reads two bits. A quarter turn of that pair predicts both readers’ later intakes and the clock mark test in **112 of 112** reserved comparisons. A signal with twice the frequency is visible in the same records. The joint records explain why one detector can look phase sensitive even when it is blind to quantum coherence. The final law and physical calibration remain open.

[How the energy of a minimal predictor could select A’s tick spacing](SPACING.md)

[Forecast plan](PLAN.md) · [Held books](held.json.gz) · [Reader](read.py) · [Two loops](../loop_test/README.md) · [Clock bounds](../period_bounds/README.md) · [Energy test](ENERGY.md)

## What A can predict

Use the [two-branch return experiment](../CIRCUIT.md). Prepare two trains in adjacent positions of a four-position cycle. Use all four rotations of that pair, masks 3, 6, 9, 12. Repeat with a stationary comparison at C by adding 16 to the mask. The mask selects the opening. No later launch supplies the turning signal. Keep the empty, alternating and completely filled patterns as controls.

The clock at each reader counts incoming payments. On credit c ask whether three different payers have just arrived consecutively. The immediately following entry is an issue for each such triple in these records. Both tests agree on all first 27 credits in these records. A's alarm is one if the latest B mark received at c is at least c. This uses the prepared credit origins. It makes no assertion that the two credits are simultaneous.

| Preparation | A | B | C |
|---|---:|---:|---:|
| Bounded 202, orientation 1, decreasing priority, original | 65180 | 65155 | 65266 |
| Bounded 202, orientation 0, decreasing, held | 65180 | 65173 | 64158 |
| Bounded 202, orientation 2, increasing, held | 65180 | 64153 | 64772 |
| Complete Level 5, orientation 0, decreasing, held | 2034 | 1937 | 1934 |
| Complete Level 5, orientation 2, increasing, held | 2034 | 1931 | 2026 |

Give a triple sign +1 and anything else −1. At A's credit 6 set X to the sign there and Y to A's sign at 3. At each subsequent three-credit mark replace (X,Y) by (−Y,X). Predict X at A, Y at B, and the alarm D at A by

    D = (1−X)(1+Y)/4.

No B data, mask, priority, scheduled time or fitted rate enters the forecast. For example A sees triples at 3 and 6 on mask 19. At 9 it predicts no triple for itself, a triple at B and a positive alarm. At 12 both groups and the alarm are absent. The same sequence recurs twelve credits later on the patch.

| Held comparison | Bounded 202 | Complete 5 |
|---|---:|---:|
| Two early signs to all three readings, 9 through 27 | 112/112 | 68/112 |
| Starting instead at every available consecutive pair, including the first | 448/448 | 184/448 |
| Control runs disagreeing at least once with the early forecast | 16/16 | 16/16 |
| B dates forecast to have a triple, C on, closed acknowledgements at C six credits later | 20/20 | 16/16 |
| Additional forecasts without a closed C report in the prefix | 8 | 12 |

The C test follows a B mark at the forecast credit, including if the triple forecast failed. C waits for the first intake acknowledging that mark to close and reports its credit. Turning off the trains and keeping C gives exactly the same closed acknowledgement dates. Turning off C breaks the six-credit prediction on every available report. These are controls on the conversion. Matched A–B and C–B registrations use separate copies with identical payment words. The counts reuse preparations and overlapping intervals. They carry no independent sampling interpretation. Local credit timing transfers here, while the [strict-order certificates](../period_bounds/README.md) allow either reader's twelve gaps to take longer.

## Can this be the missing second measurement?

At each mark the four trains give all four sign pairs. Choose equally between 3 and 12, or equally between 6 and 9, with C fixed. In both mixtures A and B separately see a triple with probability 1/2. Yet one mixture gives an alarm with probability 1/2 and the other gives zero. They swap every three credits. Mixing all four gives 1/4. These are exact proportions under **chosen preparation weights**. On bounded 202 they hold on all nine marks of each held setting. On Level 5 they hold on five of nine per setting.

This is a physical second rhythm. The product XY changes sign every three credits, giving a period of six. The [first squared loop reading](../loop_test/README.md) F over the window from c−3 to c+3 supplies another comparison on the C-on trains. Its formula and the paid alarm give

    F − D = (1+XY)/2.

The loop uses matched payments in the causal interval. The alarm uses one received mark. This last identity was checked retrospectively at all seven windows on each of the eight held C-on trains. The joint record can therefore recover the alternating parity without building a phase advance into either instrument. The second frequency is a harmonic of one prepared cycle. The measurements give no independent energy scale.

**Why the apparent interference does not select a quantum evolution.** Each mixture changes the joint population of the two signs. D is exactly the occupied-to-empty transition. Even the two signs at A alone distinguish the four starts. Any reconstruction storing all four as certain outcomes of a common measurement needs four orthogonal supports. For a quantum effect E representing D at a fixed mark, a certain answer zero forces E to vanish on that input support. A certain one forces I−E to vanish there. Thus on their span E is the projector on the one bright alternative. Its probability is unchanged by removing every cross term between starts. This conclusion holds without assuming a minimal dimension or a pure source. It uses the exact outputs for these definite preparations.

Even an apparently balanced analyser can inherit this blindness. Choose independently and uniformly one of A's marks 9, 12, 15, 18 to inspect. Each train now gives probability 1/4, strictly between zero and one. The four sharp effects sum to the identity on the span. Their average is I/4. Forgetting the choice of mark cannot convert this operation into a phase analyser. A useful replacement must mix alternatives before a distinguishing record survives, or demonstrate a reversible operation on that record including all accessible copies. [Separate control at 539](../../../../source_cone_geometry/arrivals/reciprocity/replies/pulses/echoes/hidden_histories/README.md)

## Reproduce

Use Python 3.11 or later. Run `python -IBS read.py` and `python -IBS energy.py` for the stored readings. Run `python -IB acquire.py` with the native project environment to repeat all 64 new designs, two registrations and both traversals. Each replay settles to completion and checks the saved prefix. The bounded runs use the existing radii 54 and 58. Only the retained windows are compared. The uncompressed archive SHA-256 is `01ebbf129eea8b563366bc9f6cb8a577b1c8b8e2a5f431420c52995f32765749`.
