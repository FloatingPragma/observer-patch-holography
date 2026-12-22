# A native coherent history can be replayed from its gateway counts

The active marked gateway transmits a source-phase signature to a cold receiver on the level-202 return circuit. A receiver with the source removed reproduces the complete signature from the ordinary gateway count history and the same local initial preparation. A separate both-end work assay shows exactly zero corrected loss and gain even on raw coincidences. The continuing native histories carry no intermediate sharp rung measurements. [Design](DESIGN.md) · [Histories and local observer counts](records.json)

## Run the original materials in both directions

The replay verifies 29,760 archived comparison bits and 2,880 terminal bits. At each of 16 held starts use the freely formed material at row 7,961,447 port 10 or, reciprocally, at row 7,961,450 port 8. Commission a cold marked receiver at the other port. The independently calibrated gaps agree at 0.279 radians per reference turn. Compare the original source, a cold blank and two opposite locally applied phases that preserve every source rung probability. The phase plates are supplied source controls. Every subsequent internal and cross-owner operation uses the ordinary registered schedule and local product delivery. Keep the ports coherent through twenty sweeps, with no energy read on the continuing copies. [Archive and matched local gaps](../formed_source_work/README.md)

Across two word banks and both directions, all **64** opposite-phase pairs give different full gateway histories. The phases change **665 of 1,280** individual posted counts. The held receiver's phase-sensitive probability changes by as much as **0.45738**. In the severed control both phase arms give identical receiver records. Supplying the live posted counts instead reproduces **122,880 native receiver terminal bits**, as well as every rung and phase analyzer probability at the four measured stops. The live and transplanted terminal analyzers use independent shot banks. The exact bit comparison uses paired receiver draws to test whether the histories give different responses to the same read. The eight-bit comparison words are retained for verification. Only their counts drive the transplanted material. [Receiver recurrence](CoherentGateway.lean)

## Correlated raw work has a separate local budget at each end

The freely formed unmodified source has zero mean raw loss at the first live gateway in all 64 held histories. During that same contact the coherent receiver can gain up to 0.04540 rung in its raw mean. On separate metered copies the unmodified release at held date 755 gives simultaneous positive raw source loss and receiver gain on **232** and **257** of 262,144 starts at the two stations. Each endpoint records its own material change and reserve change. A source losing a rung puts it into its own reserve, and a receiver gaining a rung draws it from its own reserve.

Both balances hold at every possible count, before either endpoint shares a report. Subtracting the measured local turn work gives exactly ((0,0)) corrected source loss and receiver gain even on coincident raw events. The local reserve instrument is commissioned for the registered product turn. The archive has comparison and terminal records and gives no separate original controller-reservoir record. [Full signed pair count and balances](records.json) · [Finite signed-pair implication](CoherentGateway.lean)

## Range and finite scope

An independent reciprocal key and retained marker give adjacent lengths of one booked offer and about two marker half-return offers. At the held opposite port they give seven offers and about fourteen marker half-return offers. Over one original sweep the ordinary local repair clocks read 3.778–4.830 at the source, 1.907–4.488 at the adjacent owner, and 3.120–4.830 at the opposite owner, in their local clock units. A physical distance requires identifying a transport speed and calibrating elapsed time to length. All boundaries leaving the source's ordinary active owner component were checked to be identity material turns at all nine counts. The opposite member used for the independent retained range lies outside that component. [Independent range and cut](../relay_cut/README.md) · [Ordinary active-component theorem](../ordinary_loop_pickup/OrdinaryPickup.lean)

The whole-history transplant closes the receiver response premise for the registered count-controlled channel, including local coherent memory. The matched metering confirms that the tested link supplies phase-dependent records while its product turns supply zero corrected work. The native channel delivering an independently calibrated energy increment, its electric source identification and a physical range remain open. OW-20 remains Partial.

From the RER root, verify the receipt and finite implications.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.coherent_gateway_history
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/coherent_gateway_history/CoherentGateway.lean)
```
