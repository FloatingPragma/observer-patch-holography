# Signed weak receiver and transient scalar on the 10M marked pair

At Mamenas–Visser row 6,396,870 port 8, observers can distinguish two applied triplet ladders across the booking with row 6,396,871 port 10 if they supply a circular reference or retain one joint SWAP comparison. At the same pair, a one-turn intervention changes the receiver's local rotational scalar in seven of eight held trials. The held receiver clocks give negative prediction gains for the fitted damped oscillation. [Design](design.json) · [Observer records and controls](receipt.json)

## Which sign can the receiver distinguish?

The source prepares either the raising or lowering instrument in the chart fixed by two marked-port bookings at the center. Each trial includes the refusal. In ordinary service, the receiving observer records the number of negative signs in the eight-shot comparison. The table gives raising minus lowering in the **mean negative fraction**, averaged over all source outcomes. The two circular references are prepared at the peer.

| Peer preparation | Difference in mean negative fraction |
| --- | ---: |
| Archived real peer | 0 |
| Positive circular reference | −0.391318 |
| Negative circular reference | +0.391318 |

With the archived real peer, the ordinary shared bank controls a common turn on two product orbitals. The signed circular meter follows that turn and reads zero mean for either ladder. A different apparatus makes **one joint SWAP measurement**, posts its sign, and retains the measured pair. Summing over both outcomes gives a receiving mean of **+0.391318 or −0.391318**. An unaltered real source and an equal mixture of ladder signs both give zero. The per-arm controlled simulations register 65,536 independent three-outcome meter readings, with a simultaneous 99% half-width of 0.0140. These are apparatus simulations on the enrolled inputs. In the original archive the two observers posted the same bank with two negative signs. [Weak receiver executable](weak.py) · [Original source and receiver bookings](../../lepton_search/shared-spectators.json)

The two supplied ladder operators commute exactly with the measured protected-sector charge. That charge has zero step under this intervention. Applying the Standard Model charged-current identification requires an observer-calibrated unit electric step and its source-linked massive vector assignment. Changing the reference or retaining the pair demonstrates sign sensitivity on the tested triplet. It supplies neither premise for assigning W⁺ or W⁻. [Charged-current theorem](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [Weak and neutral source evidence](../WEAK_AND_SCALAR_IDENTITY.md)

## Which scalar response follows a local source?

The ordinary and intervention arms share the archived schedule and random draws. At one appointed sweep the intervention omits the source-port turn at internal booking (8,9). The receiving observer posts eight ordinary SWAP signs at the **distinct internal booking (2,10)**. Both ports carry the same protected sector. The finite identity `native_trace_from_swap` gives the spin-zero probability as $(1-2p_-)/3$ for the real product triplets serviced here. This closes the local scalar readout on this construction. Calling the measured scalar a radial Higgs mode would also require the corresponding electroweak vacuum and coupling identification. [Finite scalar identity](../NativeScalar.lean) · [Electroweak composition](../../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

Each of 16 appointed interventions starts from the unaltered run. The target is read for 16 subsequent sweeps on the receiver's internal port-4 reference clock. Suppressing the receiving side of the intervening shared turn in both arms gives a causal control. Every receiver bit and conditional scalar probability agrees between these two blocked arms. Comparing the active arms, seven of the last eight starts change the recorded sign bank. The largest held change in conditional scalar probability is **0.155056**. The difference compares paired model interventions. The unaltered projection reproduces the archived internal and shared signs on sweeps 1, 2 and 1,000 and both terminal readers on sweeps 1, 2, 213, 245 and 1,000. The independent topology check establishes that the other connections on these two owners have identity turns. [Executable](transient.py) · [Enrolled topology check](../../lepton_search/shared_spectators.py)

The first eight trials select a damped sine and cosine on the odd receiver shots. The last eight test the same phase, period, decay and amplitude against a zero source contrast. Each arm reads its port-4 clock at the start of each target sweep relative to the end of its own source sweep. Matching the booking gives equal elapsed visits to within $10^{-10}$ at **116 of 128** held sweep starts. The other **12** differ by up to **1.183659 visits**. The registered fit uses the ordinary arm's clock for both measurements at the same booking. An equal-elapsed-time fit across both arms would be a different test. Each score below is the reduction in mean squared prediction error, in squared scalar-probability units.

| Source contrast | Fitted period / decay, in visits | Held odd shots | Held even shots | Held conditional mean |
| --- | ---: | ---: | ---: | ---: |
| Native turn against parked turn | 24 / 64 | −0.0000280 | −0.0001153 | −0.0002078 |
| Injected damped line | 12 / 32 | +0.001881 | +0.003309 | +0.002883 |
| Zero contrast | — | 0 | 0 | 0 |

The localized effect reaches the measured scalar. The fitted oscillation fails on both shot streams and on the conditional mean. The scope is one contact, eight held starts, four candidate periods and three decay times. The finite-cohort gains describe this replay. They give no population uncertainty for other slices, times or resonances. [Machine-readable trials](receipt.json)

## Replay

From the RER root, run the check against the deposited receipt. It reads the archived local excerpts and needs no S3 download. Counts, bank bits, design hash, labels and record structure must match exactly. Floating-point outputs allow a relative tolerance of $10^{-11}$ or an absolute tolerance of $2\times10^{-12}$ for different numerical libraries.

```sh
.venv/bin/python -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.vertex_or_transient
```
