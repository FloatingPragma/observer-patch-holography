# Can a copied optical booking carry a coherent polarization reference?

Two observers can separate coherent transport from a receiver controlled by the public booking even when the two instruments give the same arrival and energy counts. On both archived clear two-hop routes, a supplied retained comparison transfers a one-rung polarization on **one quarter** of starts and gives a raw three-axis score of **3/4**. Every replay with only classical communication and local material updates has score at most its admission probability. Erasing the phase in the relay preserves the one-quarter transition and lowers the score to **1/4**. [Counts and replay receipt](receipt.json)

## What the archived observers compare

The enrolled source at row 7,961,444 port 8 reaches row 7,961,449 port 10. Two exterior observers read the passive contacts at 7,961,437/0 and 7,961,450/2. The replay uses all 16 held source interventions and 20 appointments at each reader. It independently reproduces 24,720 archived comparison bits and 2,400 archived terminal bits. At each exterior reader 114 of 320 paired sign words change under the intervention. The exterior material read is unchanged. For each route the executable verifies the local turn and all 81 possible count pairs at its two appointments. The exterior turn is the identity for every possible word. [Original observer bytes](../photon_routes_records.json) · [Held appointments](../photon_routes_held_design.json)

For an ordinary replay, divide the material between the source side with its idle phase reference and the receiver side. Start with independent preparation across this cut. A public sign word selects a local material map on each side. The ordinary replay does not keep a joint comparison specimen. At fixed complete transcript, including any local admission outcomes, compose the two local maps separately. This holds for arbitrary earlier-outcome dependence and local memory. Any finite average over complete records keeps the admitted reference and receiver in a mixture of independent material components. The result covers a classical controller that steers the receiver strongly and knows every preceding appointment. The theorem assumes the same admission event before the two laboratories choose their readout axes. A shared quantum specimen, nonlocal readout, or initial entanglement across the cut would change that hypothesis. [Product composition and raw Pauli bound](PostedPolarization.lean)

Let $p$ be the frequency of admission and $C_{XX}, C_{YY}, C_{ZZ}$ be the paired same-minus-opposite frequencies per original start. All refusal outcomes contribute zero to the three frequencies. The finite bound is $C_{XX} - C_{YY} + C_{ZZ}\le p$. It follows by the product bound on the Bell numerator and holds for arbitrary nonnegative weights over public transcripts. It does not require equal admission rates across different instruments. A counterexample would be independent laboratories observing a score above $p$ in a common admitted event after ordinary posted turns. The archived ray procedure supplies only the ordinary output records. The reference experiment supplies quantum preparations and independent analyzers as additional controls. [Finite Bell and confidence-interval implications](../../../../../../../../Lean/ObserverPatchHolography/ChargedSpinTransport.lean)

## Same-event retained reference control

The relay uses clear paths 10 → 2 → 3 and 10 → 0 → 1 at row 7,961,449. Prepare a local two-axis reference correlated with two orthogonal alternatives in a supplied common one-rung chart. Both alternatives have the same rung reading. The receiver and relay start in their ground rung. The first and second comparison retain two material specimens and record their signed parity. The local relay uses supplied transfers on the declared clear ports. The joint report requires ground at the donor and relay, and one rung at the receiver, before the observers choose their polarization read. These readouts commute with the rung admission because both polarization alternatives lie within its accepted subspace. The signed projections and local transfers each preserve the total number of rungs on every branch. Their controls use the same chart and count the same joint event. A copied source-axis tag powers the receiver with its own local supply and matches the raw admission with a classical flag. It supplies a second control with a positive raw material gain and a separable reference. [Fixed preparation and controls](design.json)

| Instrument | Joint loss and gain per original start | $C_{XX} - C_{YY} + C_{ZZ}$ |
| --- | ---: | ---: |
| Both comparisons retained | 1/4 | 3/4 |
| Relay dephased in one common polarization basis | 1/4 | 1/4 |
| Classical tag copy with separate work supply | 1/4 | 1/4 |
| Exit blocked or source blank | 0 | 0 |

Each of two simulated readout banks uses 262,144 shots per axis and panel. The simultaneous 99% lower bound on the excess above admission is at least **0.46834 per original start** for both output routes and both banks. The dephased control establishes that the extra information is in the complementary readouts, even when the full rung-transition probability is identical. The matched reference chart, retained specimens and local relay constitute a supplied instrument. The ordinary archive supplies no such transport of an idle reference. Attaching any native optical mode to the finite light-signal theorem requires independent source-linked absorption and the matching momentum and clock premises on that mode. [Finite modal light-signal composition](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Replay from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.posted_polarization
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/posted_polarization/PostedPolarization.lean)
```
