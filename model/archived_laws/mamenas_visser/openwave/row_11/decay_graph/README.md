# A cold daughter graph for three held charged-parent lines

All six electron–muon–tau assignments fail the cold daughter comparison on
this native seam. Both observers recorded balanced material transfer in the
retained arm, including **162,647,620** arrivals with opposite rotor shifts.
Among **650,553,550** cold starts across the posted and retained arms, neither
observer recorded a changed charged daughter together with a newly positive
clear-sector line and a balanced transfer. The largest simultaneous 99%
upper limit for an ordered edge is **6.325 × 10⁻⁶ per continuation start**.
[Protocol](DESIGN.md) · [Counts, calibrations and all permutations](records.json.gz)

The charged parents are the recorded far-port outputs from the original
coherent face. Independent banks keep both neutral heralds, the parent
preparation records and all face refusals. The continuation starts with
the actual far-port marked specimen at port 0 and a fresh clear-sector
receiver at port 1 of the calibrated seam. Timing, mark location, both
rotor shifts and the charged and clear lines share the same event
record. The instrument identifies material transfer through opposite signed
shifts at source and receiver. [Held USB donor excerpts](../held_daughter_order/sources.json.gz) ·
[Face acquisition](../current_probe_tradeoff/measure.py) ·
[Signed rotor standards](../terminal_impulse_daughter/README.md)

| Continuation | Same-event record | Result |
| --- | --- | --- |
| Ordinary posted, cold receiver | Charge remains at source, clear receiver stays at its bottom line | 0 of 6 assignments |
| Retained comparison outputs, cold receiver | A mark can move with opposite signed shifts, and the daughter keeps the parent line | 0 of 6 |
| Actual neutral product from a separately watched emitter, then externally loaded | Upper clear line and genuine balanced transfer jointly recorded at ≥24.8077% of starts, with unchanged charged line | 0 of 6 |
| Supplied resonant router and cold reduced-gap receiver | All three required edges resolve, smallest lower limit ≥12.3842% | Exactly one anonymous ordering, 0 < 1 < 2 by the downward edges |

The raw positive-line rates in the third arm include refusals from
the separate emitter. On a retained injection, the arriving neutral has
already been prepared at the upper line by a distinct source. Its outgoing
energy equals its incoming energy on the measured clock. The source
record therefore removes it from the emitted-product census, even on a
genuine charged transfer. [Actual neutral emission and its current calibration](../../row_09/current_attachment/README.md) ·
[Acquisition code](measure.py)

## The measured premise establishes an exact energy exclusion

Separate quadrature experiments enclosed the first clear-sector excitation
in **[0.8793251, 0.8815661]** and the adjacent charged spacing in
**[0.3351326, 0.3374227]** radians per tick, taking the envelope of both
stations and levels. The real native turn has equally spaced lines on this
clock, so the full charged span is twice the adjacent spacing. In every
independent comparison, the margin between that full span and the first
clear-sector excitation was larger than **0.2044799 radians per tick**
at simultaneous 99% coverage. The registered one-seam instruments conserve
the sum of these two spectral generators. The executable checks energy,
sector and completeness on both the native and supplied instruments.
[Independent same-seam energy standards](../../row_09/native_energy_transfer/README.md) ·
[Checked energy and graph implications](ColdGraph.lean)

For a cold parent with charged energy loss \(d\), any positive neutral
product measured on this spectrum would require at least the first clear
gap. Whenever the apparatus obeys that energy balance without work, it
requires \(d\) to equal the energy of the product. The measured maximum
of \(d\) is strictly below that product threshold, so those events are
excluded for any exposure on this clock and domain. A work-assisted event
of that form must supply at least the measured margin. Multiple products
fall under the same implication if their sum also exceeds the measured
threshold. The literal comparison here has one resolved clear register.

The supplied router changes the clear energy scale and couples each
charged input to matched terminal states through a two-port unitary. It
conserves the resulting energy precisely and sends the mark to the receiver
on every admitted daughter event. The graph then orders the three
anonymous roles uniquely and demonstrates sensitivity to all required edges.
The result leaves physical charged-species identification open. A physical
attachment needs the same identifiable charged-current, carrier and
independently counted neutral products. The gap exclusion uses the specified
clock spectrum and does not extend to another native source or lower-energy
product family without a measured connection.

## Replay

From the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.decay_graph.measure
ruff check model/candidate_laws/mamenas_visser/openwave/row_11/decay_graph
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/decay_graph/ColdGraph.lean)
~~~
