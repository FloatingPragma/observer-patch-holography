# Can observers tell that a charge stayed whole after the stock labels are hidden?

**Yes, on two sets of actual Level 202 exchanges.** Each set has 14 receipts. Grouping identical signed changes gives five groups of sizes **2, 2, 3, 3 and 4**. Ignoring the signs reduces the five different readings to four. These counts alone force one product to carry the whole nonzero parent charge and the other to carry zero, under the additive exchange rule. No charge value, direction of transfer, colour assignment or integer grid enters the decision.

The distinction for [OW-01](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) is how the model produces those receipts. Its [electric producer](../../../coupled/electric_run.cpp#L101-L105) requires a zero on one weak input and the same response on the other input and its parent. The comparison recovers this property without consulting that calibration. Explaining why the response has to take that form remains open. **Local Partial. Full credit on hold.**

[Design](DESIGN.md) · [Acquisition](acquire.py) · [28 exchanges and hashes](panel.json) · [Decoder](evaluate.py) · [Results](verdict.json) · [Proof in Lean](Menu.lean) · [Tests](test_menu.py)

## What the observers compare

A double and a vacancy convert to two single stocks. The sender exchanges one product with a third observer, then reverses the exchange. Each end keeps three signed readings on the booked link, at opening, outward exchange and return. Subtract the opening from the outward reading at the sender. Require the opposite copy at the receiver and the original readings on return. These are sharp electric records on the same preparation. Corrected weak Z measurements belong to a separate preparation. No elapsed time is inferred from a service rank.

Each product is compared once with each of the seven possible receiving stocks, using a separate recorded delivery for each comparison. A preparation audit needs the inputs to check coverage. For that step [the reader](acquire.py) reproduces the seeded product coin and the receiver's initial letter **before opening the two electric panels**. It uses the original material loads, booked gateways, receipt copies, source and receiver keys. The audited input labels are unavailable to the final counting rule. The selection is retrospective. The release and its aggregate results were known.

| Radius 7,904 detail file | Deliveries inspected in order | Ordered inputs used | Sizes of the groups | Signed → unsigned | Returns to opening |
|---|---:|---:|---|---|---:|
| First, 0 | 58 | 14 of 14 | 2, 2, 3, 3, 4 | 5 → 4 | 14 of 14 |
| Last, 447 | 43 | 14 of 14 | 2, 2, 3, 3, 4 | 5 → 4 | 14 of 14 |

For example [1359216921 and 1359216923](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044077650765) both saw zero change. [1359225362 and 1359225363](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044077676086) saw +3 and −3 raw units. Both receivers started empty. [The three nested entries for the separate port experiment](../order_stabilizer/catalogue/README.md) record a formation with no booked delivery. They supply none of these 28 exchanges.

## The two questions

Write $u,v$ for the two unknown responses relative to an empty station. The parent response is $d=u+v$. Allow arbitrary real $u,v,c_1,c_2,c_3$. The seven references have responses $R=[0,d,u,v,c_1,c_2,c_3]$. The anonymous list consists of the seven differences $r-u$ and the seven differences $r-v$. Keep repetitions.

1. **Does any reading occur an odd number of times?** If the products have equal responses, each value occurs twice its count in a single row. A group of size three excludes this possibility. In particular two halves are impossible.
2. **Does ignoring signs remove exactly one distinct reading?** Each nonzero magnitude seen with both signs removes one. The vacancy and parent supply both signs of $u$ and $v$. The two products supply both signs of $u-v$. If both $u$ and $v$ are nonzero, their magnitudes must agree. They are different, so $v=-u$. Then $u-v=2u$ supplies a second nonzero magnitude, a contradiction.

Thus one response vanishes, the other is nonzero and equals $d$. [whole_from_counts](Menu.lean) proves this implication over the reals. Colour inputs may differ, and the test is sufficient only. With $(u,v)=(0,2)$ and colour response 1, both signs of 1 also occur. A failure would call for another comparison. The unlabelled result does not identify a charged label or polarity. For example $(0,-3)$ with all colours 1 and $(0,3)$ with all colours 4 give the same signed histogram.

## From these readings to separated charges

The comparison fixes the unordered shares in parent units. On opening the labels, the two vacancy deliveries in the first panel give $u=0,v=-3$. Three further deliveries determine the responses of the other single stocks. All three give +1. These five calibration entries predict **9 other exchanges in the first panel, all 14 in the last and all 28 formation changes**. The formation predictions use the sender's initial load and the replayed coin. The 28 primary comparisons test a different column of the same simulation. These predictions concern signed amounts. They do not predict which random product the sender receives.

A completed quiet service preserves each single. Full exchanges permute the stocks. In each sharp alternative an isolated pair therefore carries one nonzero mark, whether or not the two paths have equal probabilities. Summing the balanced outward readings cancels every interior seam. A free face circulation changes no such sum. The [finite cut proof](../ChargeSector.lean) and [separated measurements](../README.md#can-two-separated-receivers-see-half-each) exclude two sharp half readings on every such prefix with spectators accounted for. A driven turn requires a separate current budget. The conclusion applies to this source. It says nothing about confining a separately prepared colour third.

## Controls and what remains to be selected

| Sharp shares in parent units | Odd group | Magnitudes with both signs | Decision |
|---|---|---:|---|
| 0 and 1, either sign of gain | Yes | 1 | Whole |
| ½ and ½ | No | 1 | Fails first question |
| ¼ and ¾ | Yes | 3 | Fails second question |
| ⅓ and ⅔ | Yes | 2 | Fails second question |

The last case uses the same raw integer resolution and parent as the released table. These alternatives are calculated by changing the electric assignment on the same material menu. The production loader rejects them. No altered reading is attributed to the archive. If differences can merge, rounding a split of −0.1 and −2.9 to the nearest raw unit can pass both questions. Substituting one duplicate setting for another can even make halves pass. Neither an uncontrolled sample's parity nor a finite precision near zero can establish an exact result.

The [material phase comparison](../port_reference/routing/README.md) reproduces the two separate electric returns under one calibrated programme. The [unlabelled four-turn comparison](../primitive_character/README.md) establishes the exact integer alternatives, and the [partner test](../order_stabilizer/README.md) resolves two different silent directions. All three material records survive a change in electric shares. The [original admission review](https://github.com/openwave-labs/openwave/issues/723) asks for a unit that arises even though other values can be represented. Hiding the electric labels from the decoder cannot remove the assignment from the producer.

## Reproduce

Release `20261203-electric-seams-v1`, native manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. [Acquisition records](panel.json) include the signed discovery digest, catalogue index hash, first and last shard digests, code hash, seed and shot. The bounded replay verifies the discovery signature, the two compressed and expanded SQLite files, the run and catalogue manifests and the electric summary. It compares addressed native rows and checks bulk table sizes and manifest references. It does not hash the full arrays on each replay. Use the [mounted release](../../../RUNS.md#local-data-and-collider) only for acquisition. Python 3.11 or later with SQLite deserialization and cryptography is required for that step.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/catalogue_echo
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
.venv/bin/python -B "$p/acquire.py" "$archive"
python3 -B "$p/evaluate.py"
.venv/bin/python -B -m pytest -q "$p"
(cd Lean && lake env lean -DwarningAsError=true "../$p/Menu.lean")
~~~
