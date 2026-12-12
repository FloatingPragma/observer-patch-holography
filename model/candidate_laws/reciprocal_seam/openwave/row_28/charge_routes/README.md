# How many placements can one observer read through a single local exchange at a time?

Observer 0 and neighbour 1597151106 each recovered the **same 271 charges** from the 378-owner Level 202 panel, using only the signed changes on their own links in a fixed order. They also recovered the cyclically shifted list. They never needed a global clock or a copy of the sender's commands. This is a commissioned replay of full exchanges with the original sharp measurements, **not** an additional history in the released journals.

[Design](DESIGN.md) · [Input panel](panel.json) · [Outputs](readings.json) · [Replay](measure.py) · [Whole-sphere proof and sky test](GEOMETRY.md) · [Scalar implications in Lean](Routes.lean)

**Why this matters to OW-28.** The [earlier zero-error bound](../quantum_words/SUPPORT.md) held the sharp charges of the original singles fixed at each address. Here we keep their numbers fixed and ask about the *order*. On the independent preparation branch a large-component observer with continued access to the same exchanges can distinguish more than **0.56 nats per owner of the entire sphere** with the probability qualification below. The proposed horizon count is **0.407742**. This rules out identifying all these messages with independent correctable records inside that proposed horizon, under the stated conditions. It does not establish which messages an actual late observer can keep.

**Can one lifetime contain these readings?** The [detour and clock bound](LIFETIME.md) limits this serial experiment in one renewal lifetime, conditional on a per-record budget. The [addressed-load comparison](../sealed_loads/README.md) uses a different alphabet and delivers many records per appointment.

## Preparation and detector

Use the [sharp electric cohort](../../../coupled/electric_run.cpp#L109-L172) on release `20261203-electric-seams-v1`, shot zero. A single present before the repair always has a quiet or declined primary comparison. A five-outcome sharp comparison gives its charge in thirds of e. Keep the primary load readings, enrollments, strict outcomes and component fixed. The only symbols are −3, 0 and +1. Distinct colours giving +1 are one symbol. No electromagnetic balance across an unmeasured exterior is assumed. All readings are **changes** on the same link.

There are two different uses of the same operations.

1. A sampled source. The original single charges are random observations. With the independent draws stipulated in the [counting argument](GEOMETRY.md), every placement at fixed inventory has the same probability. The acquisition uses the actual archived readings and a fixed blind rotation, without injecting a charge word.
2. A selectable write. **If** serial [booked full swaps](../../../electric.py#L55-L58) are admitted, applying successive transpositions permits any rearrangement of these same singles with no new charge, label or command shown to the decoder. For a simple path with d edges traverse the edges once then retrace all but the last in reverse order. This swaps the endpoints and restores all intermediates. Such transpositions generate every permutation. The writer must control its bookings. That setting is supplied. The production campaign admits only one exclusive sibling reservation per four-child star. It did not perform this general rearrangement or the serial readout.

Select the original singles in ascending address order, independent of charge. For each address route its stock to a reader along a shortest enrolled path (ties by slot order from the reader). The reader compares its last link immediately before and after the last exchange. Undo the whole path before the next query. No other booking intervenes. If this is the reader's home set the entry to zero. The payment for a query at path length d is 2d exchanges, two at the receiver for d positive. The receiver can number those local comparisons by its own commits. There is no claim of a calibrated proper duration for the intervening travel. Reservations, restoration and sufficient local memory are explicit access assumptions.

The [exchange law](../../../electric.py#L29-L58) gives the reader's outward change yᵢ = qᵢ − b, where qᵢ is the charge of the queried stock, and b the reader's home charge. The other endpoint sees −yᵢ. The reader can recover the whole list by adding one common offset. At fixed inventory the sum fixes that offset. Even with no inventory, a difference between two distinct readings fixes the ordered pair of charges because all six nonzero differences of −3, 0, 1 are distinct. With constant words and no independent pilot this last argument fails. For a receiver among the singles all three constant words give the all-zero list. The [tests](test_routes.py) enumerate every word up to length seven, verify the missing-pilot ambiguity and independently decode the deposited records.

This argument uses no access to a fluctuating absolute electric reference. On the sharp branch each transfer is an integer. A deterministic change error less than half a third, or independent bounds below a quarter of a third on each of the two readings, suffice by rounding. A real repeated measurement would need its own limits on cumulative failures. The exact sharp comparison does not assert an ideal measurement on a coherent superposition of different charge words.

## What was measured and what was replayed?

The [archive verification](measure.py) checks the registered kernel digests, complete small-sphere archives and the bounded 378-owner panel in the two cuts. The panel contains offset, original load and all eight electric bytes in the [published convention](../../../runs/level202-r7904/material/electric-summary.json). The [port table](../quantum_words/ports.json) fixes enrolled paths and identifies formed relays. The checks reproduce the single outcomes from the independent shot keys, test primary divergence changes and compare both signs of the actual booked exchanges and inverses. Three panel booking ends with partners outside the panel are reported separately. No larger aperture was searched. The two nested cuts are a consistency check, not independent experiments.

| Domain | Readers | Reachable / examined | Counts of −3, 0, +1 | Actual complete bookings checked | Exchanges for each reader per scan | log M per examined owner |
| --- | --- | ---: | --- | ---: | --- | ---: |
| Level 1 | 0, 16 | 80 / 80 | 14, 10, 32 | 14 | 742, 850 | 0.631240 |
| Level 2 | 0, 64 | 317 / 320 | 54, 43, 124 | 55 | 5,904, 5,608 | 0.664733 |
| Level 202 panel | 1597151118 (observer 0), 1597151106 | 378 / 378 | 62, 56, 153 | 60 | 6,650, 6,576 | 0.692021 |

The actual sibling bookings calibrate a **single** comparison. At Level 202 the first eight replayed changes at observer 0 are 0, 0, 3, 0, 4, 3, 4, 4. Its neighbour has a different baseline. Both recover −3, −3, 0, −3, 1, 0, 1, 1. The tests use the same agreed words for the two scans and check every original and shifted entry. The two readers can operate in sequence, since an immediate inverse restores the stocks and link changes. If both measure only after the inverse, every difference vanishes.

## Exact count, timing and loss of access

For s original singles in this component and charge multiplicities a, b, c, the number of placements is M = s!/(a! b! c!). This exhausts the tested alphabet. The serial reader distinguishes every pair, hence this is also its exact zero-error code size on a fixed inventory. The bound applies to each receiver separately and to their joint reading. The observer family can require *each* of them to recover a word. No multiplication of separate local counts is justified. Here one message is a charge arrangement, not an order of gate commands, a colour label or a field circulation.

Free face steps between completed comparisons preserve the charges. An arbitrary finite free wait before the scan therefore changes no yᵢ. A known intervening permutation can also be inverted. Under the [public support theorem](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L99-L143), the latter uses one decoder per known continuation. If an arbitrary unreported permutation is part of **one stochastic channel** before the first retained reading, every input can lead to the very same arrangement. Even allowing the two receivers to pool the specified readings gives only **one** guaranteed message. This does not erase a reading already committed in an immutable journal. The loss test concerns when the receiver first gains access. A missing enrolled path likewise prevents a remote query on this instrument. Conversely the right to start a query at every finite wait gives no last time to send within the component.

## How many trips?

Using the same scan in fixed order, the calibrated reader first exceeds the proposed density for the **378-owner region** after 141 queries. The [prefix calculation](GEOMETRY.md#how-many-records-would-the-receiver-actually-need) counts every distinguishable prefix and proves a full-sphere threshold on the independent branch. It does not assume a physical duty limit.

## Horizon implication and replay

The [geometric argument](GEOMETRY.md) proves a high-probability implication on a fixed Level 202 sphere under independent draws, including a component-size test that observer 0's observed past passes. It is not a posterior claim about the unseen completion of the archive. The rates in the table are local, not scaled up. If the serial message space belongs to one physical horizon, the conditional upper edge of the vacuum rate is **47.16 km/s/Mpc**. This is incompatible with the proposed quarter area on those access assumptions. Which records are public after late causal evolution, whether the serial operations fit that domain, and the physical horizon identification are open. **OW-28 stays Open.**

Release run manifest SHA-256 values, in order, are `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`, `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` (radius 3,000) and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` (radius 7,904). From the research repository with its Python packages, run the first four commands offline. The fifth also reads the bounded panel and small electric files from the mounted release. It verifies selected data against the deposited records without hashing the entire external arrays.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.charge_routes
python3 -B -m "$m.measure"
python3 -B -m "$m.estimate"
python3 -B -m "$m.access"
python3 -B -m unittest "$m.test_routes"
python3 -B -m "$m.measure" --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
cd Lean
lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/charge_routes/Routes.lean
~~~
