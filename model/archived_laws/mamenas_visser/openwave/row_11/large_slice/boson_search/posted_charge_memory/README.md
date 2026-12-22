# Weak order through archived posted service words

Observers can distinguish the order of the actual posted turns on ports 8 and 9, even though neither order transfers a charge. Recombining the two orders gives a dark outcome as often as **0.73924449** on the prepared panel. The same outcome carries no opposite-address charge and includes arrivals outside the transported two-line code. [Executable](__main__.py) · [Observer receipt](receipt.json)

## Freeze the bookings and calibrate the readers

Use owner 6,396,870 and the 8 → 9 X booking with byte `41` in sweep 2. Take the ten appointments involving either endpoint in each of sweeps 1, 2 and 1,000. These comprise nine internal services and the active shared gateway from port 8 to peer port 10. The earlier geometry replay verifies that the other gateways act as the identity. Replaying the two enrolled owner histories through sweep 1,000 confirms 1,488 original posted bits and 240 terminal bits on the captured dates. The first five appointments of each word form block A and the next five form block B. Their exact byte sequences are fixed across the comparison arms. [Pinned archive extraction](../../lepton_search/SHARED_SPECTATORS.md) · [Archive replay](../../lepton_search/persistent_x_loop/README.md)

Prepare a marked X reference and a clear host in either order. Independently meter each address charge and the shared link level. The two launch preparations give right-address charge and electric readings (0,0) and (+1,+1), with the same compensated Gauss readings. Separate calibration copies follow the archive order A then B and give the orthogonal terminal code used in every arm. Additional launch copies use equal real and oriented superpositions of the two lines. The Coulomb clock sets the marked-minus-clear unit. [Prepared charged address pair](../charged_address_doublet/README.md) · [Coulomb reference](../../lepton_search/electron_spin_charge.md)

The ordinary instrument uses the fixed word and retains the first addressed sector read. Later sector projectors repeat the occupied sector at their own address. In the coherent control, a fresh path flag sends the same preparation through either A then B or B then A using the deposited settings, with no intermediate sector read. The apparatus recombines the flag in real and quadrature bases. These are supplied controls on the booked turns. The archive supplies the A-then-B word and ordinary comparisons.

## Join order, code closure and charge on each arrival

Each row gives the probability per offered start, before conditioning on a flag or code outcome. The right launch has the mark at 9, so a successful opposite-address charge event would carry that mark to 8 and return the link to zero.

| Sweep | Real dark probability, right launch | Joint real dark and outside code | Joint real dark with opposite charge and compensated link |
| --- | ---: | ---: | ---: |
| 1 | 0.09855701 | 0.08884353 | 0 |
| 2 | 0.73924449 | 0.19276207 | 0 |
| 1000, held | 0.63909785 | 0.23065179 | 0 |

Both coherent flag bases and both native sector branches give zero opposite-address charge on either sharp launch. The native word also commutes with the separately supplied link-phase plate and gives zero in their order comparator. Both simulated banks resolve the outside-code dark outcome on all four launches at all three bookings. Each bank uses 1,048,576 starts per offered read. The simultaneous 99% probability radius is 0.002182.

The supplied bare swap of the two live specimens moves the mark with probability one and fails the compensated Gauss comparison on every start. The dressed swap instead steps the link and the destination charge together, carries the original X tag with probability one, and stays in the transported code. Combining this swap and the link plate gives dark order with probability one within the code. The orthogonal Y control carries charge but gives zero in the X detector. The blank has no mark. The native SWAP sign bank compares expendable stock copies for setting selection, while these added swap controls act on the live code specimens.

## Finite implication

Every fixed-setting posted amplitude branch commutes with the calibrated right-address charge projector. The same holds for the registered sector projectors. The Lean closure lemmas carry that property through arbitrary finite compositions and coherent sums of those branches. For an input with sharp right-address charge 0 or 1, every branch therefore gives zero probability for the opposite charge reading, even if observers erase a history flag. The unit-step condition from the charged-current dictionary requires a nonzero action to change that measured charge by one. An action commuting with this charge satisfies either signed step identity only when it vanishes. This excludes a charged ladder built from the tested posted operations on this two-address code. A native coupling that acts on the live charges and the compensating field together remains an open premise. [Posting and sector rule](../../../../../SPEC.md) · [Finite closure and unit-step test](PostedCharge.lean) · [Charged-current dictionary](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

Replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.posted_charge_memory
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/posted_charge_memory/PostedCharge.lean)
```
