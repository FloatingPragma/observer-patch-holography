# Static colour separation in the Mamenas–Visser law

**Local disposition — OW-22 remains open.** On four finite carriers, two observers can separate a pair of correlated qutrit markers, hold the endpoints fixed and compare passive clock calorimeters. For the tested energy, two pinned markers cost precisely the sum of the two single-pin readings at every separation. Observers can measure a conserved flow of the native marker, and can also store work proportional to the length of a prepared hot strip. Neither record enforces residual energy between the pinned markers after cooling. The required precursor is a conserved colour flux for which every admissible relaxed configuration leaves a calibrated, strictly positive cost per occupied link. [Local draft](CELL.md) · [Derivation and receipts](METHOD_NOTE.md)

**Scope**: The unrestricted six-slot candidate, two registered pair sources, cold-store measurements in the pinned sector, marked/blank route offers and supplied controls. All laboratory counts here are seeded simulations. The literal criterion is a linear inter-charge potential near 1 GeV/fm. The official M10 entry still evaluates Interval Echo. M5 obtained partial credit for an inter-core linear term with a supplied tension normalization. [Criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L126) · [M10](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L458) · [M5](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L188)

## What observers can resolve

Each sign and relocated marker is retained. Across 82 ordered port labels, 11,808 matrix-unit comparisons verified the recorded transfer including its action on an entangled reference. Every released host on this route returns to its original tracial material on each hold or move. Two simulated laboratories each followed one route at every radius, with all 226 attempts at a whole route reaching their target. The largest predicted failure bound per whole route under the twenty-offer cap was 0.000061. The appointment log still records motion and the apparatus still supplies its routing. [Contact construction](instrument.py) · [Signs, addresses and endpoints](results.json)

| Cells | Greatest source-0 distance, hops | Unordered pairs outside one contact | Connected passive clock energy, rungs | Two-source distinguishability at the farthest pair |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 36 | 0 | 0.327254 |
| 20 | 14 | 28,050 | 0 | 0.886120 |
| 80 | 32 | 457,800 | 0 | 0 |
| 320 | 64 | 7,360,800 | 0 | 0 |

The last column is total variation for the *joint* sign, donor and store readings of two separately enrolled terminal pair sources. A reader confined to one pin has the same marginal in both. At 64 hops two tracial pins had two rungs in the combined donors and stores, exactly one rung reaching the stores in expectation. The simulated stored means were 1.000377 and 0.998316 rungs. Cutting the output and reading replacement cold stores gave zero. A separate control supplied one energetic flux link per required hop. Its passive stores read 31.99425 rungs in the first lab against 32 expected at the same distance. Each setting used 1,048,576 original starts. The simultaneous 99% radius for the registered bin probabilities was 0.002736. [Raw endpoint and control counts](results.json)

## The two native positive signals

Reading the marker's sector on both sides of each crossed seam determines a signed conserved current, including on an out-and-back route. Each recorded SWAP sign is equally likely to accompany a move or a hold. The signed current uses the change of location. A completed crossing can have a positive SWAP sign and zero stored material work. [Route ledgers](walls.json)

With blank ends, two sector walls surround one contiguous occupied interval on a registered path. All 364 such words through twelve sites have width equal to their marker count, which each native contact preserves. Increasing the width from one occupied site requires additional tagged material. A separately prepared 16-site hot interval initially held 16 rungs. After eight native cold contacts per site the two laboratories found 0.062410 and 0.062452 residual rungs against 0.0625 expected, with the same walls. An originally cold interval gave zero at the same width. The stored heat has an observable initial source. [Wall and cold-store experiment](walls.py) · [Original counts](walls.json)

## Energy and length in laboratory units

The sector-one rung measured 0.33629690 radians per maximal internal service. The earlier muon moving standard and proton charge-radius standard supply independent physical anchors for their specific apparatus. If one maximal service equals one guide clock unit and one separation hop equals one standard face edge, the **installed** link tension would span 0.6001–0.6090 GeV/fm for the geometric face reader or 0.6691–0.6776 for the maintenance reader, at the central physical anchors. The proton-radius standard has a separate 0.0762% relative uncertainty and the muon mass a 0.0000022% relative uncertainty. A length assignment giving double length to gateways keeps all observed face lengths and dimensionless route records while assigning 87 face units to the same 64-hop route. Identifying the hop rod with a common physical length would require an independent gateway comparison. A rescaling preserves the measured zero connected native slope. [Scale calculations](walls.json) · [Energy standard](../../row_09/packet_charge/README.md) · [Spatial standard](../../observer_metrology/charge_radius/README.md)

## Replay

From the reverse-engineering-reality root, the first command independently reconstructs all 72 plate tables using Python's standard library. The next two regenerate both receipts. The final commands check independent test cases and the finite inequalities.

~~~sh
python3 -B model/candidate_laws/mamenas_visser/openwave/row_22/native_separation/verify.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.native_separation --check
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.native_separation.walls
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_22/native_separation
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/native_separation/StaticColour.lean)
~~~

The headline verifier rejects an inserted native string debit with its `--mutate-link` switch. Its `--require-full` switch exits unsuccessfully for this candidate disposition. Both designs were locally frozen after the earlier candidate experiments were known. No public prospective registration or outgoing-version audit is claimed. [Initial design](DESIGN.md) · [Wall follow-up design](WALL_DESIGN.md) · [Submission guidelines](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md)
