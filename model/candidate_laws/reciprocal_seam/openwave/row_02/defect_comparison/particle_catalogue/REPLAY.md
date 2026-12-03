# Native screen replay

The browser reads 504 spatial tiles covering the two registered reporting regions. A window selects complete footprints by their minimum-address formation endpoint and supplemental station records by their own addresses. The Level 13 chart has 36 populated tiles and the Level 202 chart has 468. Each tile spans 384 integer chart units along two ancestor-triangle axes. Its checksum is in the release manifest. A station lookup also includes formations with an endpoint or booked receiver at that station, including a formation whose anchor falls just outside the selected window. [Formation and booking inputs](formed-inventory.json) · [Tile producer](replay.py)

## Which observations make a frame?

Each marked seam has a specified lower-address source, original partner, signed formation reading and dependency rank. Native rank orders conflicting appointments. Grouping independent appointments by rank makes a reproducible playback order. It supplies neither proper time nor energy per tick. A face appears at the corner identified by its minimum native directed-edge key. The producer verifies both canonical face locations against the two oriented native gateway triangles at **every** complete marked seam. Signed face sums are readings of the settled formation cut.

A granted terminal appointment subsequently compares the original weak stock across a single native gateway. The replay identifies the booked receiver and its copied detector bit where observed. Scheduled stock transfer and chart compensation use the registered outbound and return operations. Animation between addressed stations interpolates their screen positions. The marked repair remains at its original stations. Each booked source records a raw exposure and a chart-compensated exposure in units of π/6, together with matched clock quadrature bits. These are exposures of the specified instrument on two cohorts. Measuring transit duration or maintenance work per physical tick requires a clock on that process. [Native exposure and readout schema](../../../../coupled/row_schema.json) · [Service ranks and work definitions](seam-readings.json)

Each formed seam is oriented once by its lower-address source. A supplemental station retains its own inventory identity, so a pair of supplemental station rows may refer to the same forming seam and booking. Use the pair of native endpoint offsets to count formations. A directly read terminal sign requires the axis, source, receiver, measurement arm and preparation. An unavailable receiving copy is stored as null. A name or matching sign alone cannot certify a moving topological excitation. [Formation accounting](formed_inventory.py) · [Settled enclosure comparison](TOPOLOGY.md)

The following exposure counts cover every acquired formed source in the reporting core, including 83 routes with an exterior participant. Each comparison adds exactly 84 script steps for chart compensation. Three command durations and the parked command account for the four distinct exposure pairs. [Native exposure script](../../../../coupled/coupled_run.cpp) · [Replay extraction](replay.py)

| Raw exposure | Compensated exposure | Level 13 sources | Level 202 sources |
|---:|---:|---:|---:|
| 96 | 180 | 110 | 989 |
| 97 | 181 | 984 | 12,667 |
| 98 | 182 | 10,417 | 138,634 |
| 107 | 191 | 999 | 12,676 |

## Native screen wiring

The native wiring view covers **every archived observer station**, including the stored exterior rings. The green links join two native station centroids named by the archived graph. The exporter checks the opposing slot, both enrollment decisions, agreed appointment rank and reciprocal sharp-load words on every internal link. At a viewport edge a station keeps the address and reciprocal slot of a peer just offscreen. If the peer lies outside the archived graph, its directed slot is marked exterior. The Level 13 archive also supplies the external address. The Level 202 cropped adjacency supplies a missing-peer sentinel there. [Native wiring and exhaustive comparisons](native_wiring.py)

| Archived wiring | Level 13, first shard | Level 202, core and halo |
|---|---:|---:|
| Archived station rows | 1,048,576 | 14,382,469 |
| Reporting rows | 1,024,144 | 13,504,501 |
| Buffered rows outside the reporting cut | 24,432 | 877,968 |
| Gateways with both endpoint rows | 1,571,328 | 21,566,736 |
| Mutually enrolled gateways | 1,380,546 | 18,952,931 |
| Directed outer slots lacking a peer row | 3,072 | 13,935 |

The chart projection preserves the displacement of each of the three observed native slots. To recover a station address from its displayed centroid, the reader reverses the native child maps until it reaches the ancestor triangle. The source data supply which native slot leads to which peer, which stations enrolled, their initial and settled loads, and the service receipts. These decisions are local to the selected sphere and history.

## Optional propagation model

The comparison uses the exact eight-ring native graph around a tagged formation on each board. Start every edge register at zero. Toggle bonds along a prescribed simple closed path and independently measure the parity of edge registers on a surrounding cut. The first flip gives odd readings at its two endpoint stations. Each further flip advances one endpoint. The closing flip removes both odd endpoint readings and leaves a closed loop of flipped bonds. The parked preparation performs only the first flip.

Summing the incident-bond parities at every enclosed station counts each inside bond twice and each crossing bond once. Reduction modulo two proves equality to the enclosing cut reading for every such region. The Lean proof also derives the two endpoint readings for any finite walk and their cancellation on closure. The producer checks the enclosure identity at every phase on both preparations, for every radius-zero, one and two ball with complete incident gates. Each 109-station patch gave 5,850 comparisons, including a five-hop separation before fusion. The fixture records each endpoint set, the closed paths, every enrollment and the native material hashes. This test establishes endpoint transport and fusion for the explicitly supplied Z₂ update on the archived graph. A claim about the Reciprocal Seam repair law would require that law to supply and update this bond observable. [Checked finite implication](propagation_contours.lean) · [Construction and checks](propagation_patches.py)

## Reproducing the static assets

From the research checkout, run the following commands with the authenticated native archive cache directories. The static output is written beneath the sibling Atlas checkout at `LSS/data`. The final command verifies the comparison byte for byte against the checked-in fixture.

```sh
.venv/bin/python -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.native_wiring --l13-cache /path/to/l13 --l202-cache /path/to/l202
.venv/bin/python -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.replay --l13-cache /path/to/l13 --l202-cache /path/to/l202
.venv/bin/python -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.propagation_patches --l13-cache /path/to/l13 --l202-cache /path/to/l202 --verify
```
