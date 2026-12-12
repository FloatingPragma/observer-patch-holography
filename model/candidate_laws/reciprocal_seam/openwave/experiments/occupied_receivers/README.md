# What arrived at a receiver that was already occupied?

Five Level 202 observers each held a double when a product of an earlier local conversion arrived by booked exchange. Three saw no change. Two saw a rise of three raw electrode units. **Those two distinct readings fix the charges of both products relative to a vacancy.** One has zero charge and the other carries the whole parent charge. The observer who saw a rise of three received the **neutral** product. The rise came from the departure of the negative double.

[Design and sources](DESIGN.md) · [Paired records](records.json) · [Decoder](check.py) · [Finite implications](Inversion.lean) · [Collider controls](collider.mjs)

[Independent listener reconstruction and resolution](RESOLUTION.md) · [Review across the three tests](AUDIT.md)

## Two observations suffice

Use the vacancy as the zero for differences and let $d$ be the response of a double. The two products have responses $u,l$, in either order. The [registered repair and full exchange](../../../SPEC.md#electric-seams) give

$$
u+l=d, \qquad a=u-d=-l, \qquad b=l-d=-u.
$$

Two **different** changes at doubles exhaust this two-product menu. Hence $d=-(a+b)$ and the unordered pair is $\{-a,-b\}$. One value cannot suffice in this class. A zero change alone fits both a neutral pair and a product carrying its parent's full charge with an unseen neutral partner. The calculation works over the reals. It uses no integer grid, stock labels, charge scale, birth electrodes or deliveries to empty receivers. It requires the same pair of possible responses at every such conversion, additive conservation and the full exchange of the signal for the double. A different reference for the vacancy shifts all absolute stock values together.

At 0 and +3 the parent reads −3. Each product either carries that whole unit or is neutral. Two equal halves would give only +1.5 at the receiving doubles. On this common two-product domain both the equal split and the offset ambiguity are resolved by the observations. In general if each distinct change is known within ε, the partner is known within ε and the parent within 2ε, provided the two intervals are disjoint. The deposited simulated changes are exact.

## Same event, two different records

These are native owner keys on the radius 7,904 cut, seed 2026120202. Each row uses the same sharp shot across primary repair and idle exchange. Read the receiver's change after subtracting its own primary value. The sender's entry has the opposite sign and the inverse exchange restores both readings. At formation the former vacancy records the sender's charge if it is the sender, otherwise the partner's. The last column gives the predicted and archived value there. The slot and both copies of each reading are in the [receipt](records.json).

| Receiving double | Sender | Change | Incoming | Partner | Former vacancy | Prediction / record |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| 1553065067 | 1553065065 | 0 | −3 | 0 | 1553065065 | −3 / −3 |
| 1553065611 | 1553065609 | 0 | −3 | 0 | 1553065609 | −3 / −3 |
| 1553066359 | 1553066357 | 0 | −3 | 0 | 1553066365 | 0 / 0 |
| 1553066987 | 1553066986 | 3 | 0 | −3 | 1553066986 | 0 / 0 |
| 1553066999 | 1553066997 | 3 | 0 | −3 | 1553067005 | −3 / −3 |

The single initiating window contains 4,096 owners. Of these, 3,371 made no booking, 645 booked a different kind of receiver, five sent a formed stock to a double and 75 sent a prepared single to a double. All 202 distinct births touching the window fall inside the predicted support, 116 at −3 and 86 at zero at the former vacancy. The complete Level 1 sphere has no formed arrival at a double. Its three birth readings are zero and its two prepared arrivals give 0 and 4. It tests the inferred support but cannot fit the pair independently. Material cuts order operations. No duration or free transport is inferred.

## Where the third enters

The [material comparison](../../row_12/unified_character_check/README.md#the-charge-comes-from-the-port-response) supplies a hypothesis to test. If three equal colour responses and the two weak responses have zero trace, $3c=-d$. That predicts $c-d=+4$ at an occupied double. Of the 75 prepared arrivals, 45 gave +4, 16 gave +3 and 14 gave zero. Conversely, +4 is outside the inferred weak set and gives $c=4-3=1$ directly if the other three single labels share one charge. Without that equivalence, at least one additional single response is resolved. No identity of a particular colour or quark flavour is inferred.

The inferred values predict all three steps at 67 vacant receivers and all seven differences at 531 single receivers in the [two other windows](../../row_12/vacant_receiver/gates.json). These are predictions of the allowed readings. They do not predict which unidentified stock a given booking carries. The records were available before this retrospective comparison.

## What could have been different?

The [Collider check](collider.mjs) uses all four strict output terms in each orientation, then exchanges each product with a double and reverses the exchange. It uses all five prepared single inputs. These are finite column calculations. The comparison laws reuse the same material terms, swapping rule and directed links, with the electric increments recomputed in half steps.

| Electric rule | Product arrival changes | Prepared single changes |
| --- | --- | --- |
| Registered | 0, 3 | 0, 3, 4 |
| Colour set to a whole positive unit | 0, 3 | 0, 3, 6 |
| Add half a unit per load | −1.5, 1.5 | −1.5, 1.5, 2.5 |
| Give both weak products half the negative unit | 1.5 | 1.5, 4 |
| Double every response | 0, 6 | 0, 6, 8 |

The shift per load changes the parent to zero. It gives opposite halves. Only the next row tests the same-sign split. The colour control leaves the birth completely unchanged. At common doubled gain the ratios agree.

The [production reader](../../../coupled/electric_run.cpp#L101-L105) requires zero charge on the upper and equal charges on the lower and the double. It [writes the booked change](../../../coupled/electric_run.cpp#L152-L165) from those calibrated charges. Thus the inference identifies what the meter measures and tests the correspondence between records. Its success cannot independently select that meter. The comparison laws that change the weak assignment use the separate harness. The production loader would reject those assignments.

**Standing.** OW-01, OW-09 and OW-12 are locally Partial. OW-01 has an exact exclusion on the identified products. A law-selected unit beyond the electric calibration is open. OW-09 has two identifiable booked neutral transfers on these records. A light product of a decay needs an energy or recoil comparison on that release. OW-12 has a sharp third relative to the weak unit on this instrument. The choice of electric coupling and whole exterior readings for a confined sector require independent arguments.

## Replay and custody

Release `20261203-electric-seams-v1`, [workspace run manifest](../../../runs/manifest.json) SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The [archive extractor](acquire.py) checks each run manifest, sizes, the small-sphere hashes and the local comparisons. It uses bounded reads of the Level 202 files. Their full digests are listed in the [run manifest](../../../runs/level202-r7904/manifest.json). The receipt stores births as vacancy key and slot, double key and slot, and both signed changes. Double bookings store receiver key and slot, sender key and slot, former vacancy key or null for a prepared sender, then primary, outbound and inverse readings for the receiver and sender.

Run from the RER root with the Collider checkout beside it. Set ARCHIVE to the observations directory in the [run guide](../../../RUNS.md#local-data-and-collider) for the last command. Only explicit `--write` replaces the saved record.

```sh
p=model/candidate_laws/reciprocal_seam/openwave/experiments/occupied_receivers
python3 -B "$p/check.py"
node "$p/collider.mjs" ../large-defect-collider
python3 -B -m pytest -q "$p/test_occupied.py"
(cd Lean && lean -DwarningAsError=true "../$p/Inversion.lean")
python3 -B "$p/acquire.py" "$ARCHIVE"
```
