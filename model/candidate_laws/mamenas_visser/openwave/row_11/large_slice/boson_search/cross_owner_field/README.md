# Field work across an archived optical gateway

A transverse source inside one observer's twelve-port cell gives zero field and store gain at a different owner when the field action uses only local triangular faces. A supplied spanning face on the same certified gateway circuit gives a signed pickup flux of **0.011188034544** and a store gain of **0.000041454091** at model step 11. Each source debits **0.5 model energy units**. The matched receiver work agrees with its measured store gain. [Replay](__main__.py) · [Receipt](receipt.json) · [Finite receiver support](ReceiverSupport.lean)

## Use the same observer addresses

Use source row 7,961,447 port 10 and pickup row 7,961,450 port 8. Replay the original shared postings and terminal detector words on the six-owner circuit through rows 7,961,437, 7,961,449, 7,961,450, 7,961,447, 7,961,436 and 7,961,438. This checks 29,760 original comparison bits and 2,880 detector bits. In the 320 held replay appointments both ends of the marked return have identical material and posted words between the ordinary and parked-source arms. Every allowed posting commutes with the local marked-sector projection, so the registered load at each end has zero change at that booking. The ordinary record fixes the addresses, local comparisons and mark readings. [Certified circuit and byte ranges](../closed_return/README.md) · [Paid phase witness on this marked return](../coherent_optical_work/README.md)

Use six copies of the field operator's twelve-port carrier, with one oriented link for each certified gateway and twenty triangular faces per cell. Follow the shortest path inside each cell from its incoming to its outgoing port, breaking ties by port order. Those paths and the six gateways form an oriented 18-seam closed walk. Compare the local face action with the action that also uses the closed walk as a supplied face. On the source and pickup owners, use the first sorted local face containing the registered port and sharing a seam with the walk. These faces have ports (2,6,10) and (3,6,8). The source and pickup settings are the same in both field arms.

## Read the two ledgers

At step 1 send a closed current around the normalized source face with the metered store switch. At step 11 switch a parked cold store into the normalized pickup face. The switched current is proportional to the difference between the outgoing and incoming field midpoint amplitudes in that face mode. Compare the change in each store's squared amplitude divided by two with the separately computed staggered field work. Keep the source orientation, vacuum and parked pickup controls. Both field arms start from zero field perturbation and have zero current boundary and electric divergence at every appointment. [Source and pickup work identity](../sourced_field_capture/FieldLoad.lean) · [Scaled field work](../../../../../../../../Lean/Screen/ScaledMaxwellStability.lean)

| Field action | Source debit | Signed pickup flux at step 11 | Pickup store gain |
| --- | ---: | ---: | ---: |
| Local faces | 0.5 | 0 | 0 |
| Spanning face | 0.5 | 0.011188034544 | 0.000041454091 |
| Spanning face, reversed source | 0.5 | −0.011188034544 | 0.000041454091 |
| Spanning face, vacuum | 0 | 0 | 0 |

With the spanning face, the first integer-appointment signed pickup flux appears at step 3. An early step-2 pickup receives 0.000054253472 model energy units while the face flux at the start of that appointment reads zero. The electric midpoint work and the integer-appointment circulation are distinct readings. Parking the pickup switch gives zero store gain. The step is 1/4 in model field time. Its Courant value is 0.327254248594 with local faces and 1.219501327297 with the spanning face, both below the stability ceiling of four.

Let $C$ be the matrix of face circulations, and let $s$ and $p$ be the unnormalized source and pickup faces. The receiver's block of $C^\mathsf{T}C$ is independent of all other cells under the local face action. The source leaves this block undriven. The finite support implication then gives zero receiver field at every appointment, so the cold pickup switch has zero incident amplitude. Adding the spanning face $w$ gives the cross term $(w\cdot s)(w\cdot p)$, which changes $p^\mathsf{T}C^\mathsf{T}Cs$ from zero to −1. Both arms use the same addresses, source debit and charge-balance condition. [Finite support and pairing](ReceiverSupport.lean)

The field comparison establishes geometry-dependent energy delivery on the two supplied face actions. Its spanning-face coupling is an extra operator on the entire circuit. The archived mark and sign records leave the corresponding native electromagnetic current and circulation unread. An attachment to the retained optical phase witness needs a shared calibrated field read on the same paid events. [Finite light-signal hypotheses](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Replay from the research root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.cross_owner_field
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/cross_owner_field/ReceiverSupport.lean)
```
