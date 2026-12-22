# The occupied gateway changes the pairing on a recorded work event

On the same sweep-48 release, the center receiver shares an entanglement witness with the separately enrolled link reference whenever the cold receiver records its highest clock level. This holds for all 16 arrival sign words and both signs of the two new contacts. The cold receiver acquires two calibrated rungs on those trials. Copying the link's level label removes the pairing witness while preserving the complete work distribution. [Design](DESIGN.md) · [Same-start observer records](records.json.gz)

## Recovering a rung from both ends of one prepared link

On the sweep-48 source cell, enroll the native negative exchange at ports 2 and 11 with one rung shared between them. Couple port 2 to the cold receiver at 3 using its archived four-negative setting. Couple port 11 to a second cold receiver at 4 and compare the two receivers on seam 3–4 at zero turn. These two receivers test the source-side pair at one seam of separation. Both its marginal occupations and its total input energy are identical after copying the link-level label.

On the same starts, keep the signs of the two taps, the joint exchange sign, the residual donor and receiver energies, and the reading of a supplied two-level weight. A reversible, energy-conserving gate exchanges the antisymmetric one-rung receiver combination with the raised weight and two empty receivers. Its symmetric calibration leaves the weight down. The independently clocked receiver spacing is about 0.336 radians per comparison period. The weight is supplied with this same spacing. Each station keeps 2,097,152 starts per arm, including the half refused by the link preparation.

| Per admitted link | Mean rungs captured by both receivers, including discharge | Probability the weight gains one rung |
| --- | ---: | ---: |
| Coherent pair | 1/2 | 3/8 |
| Copied pair | 1/2 | 1/4 |
| Coherent pair, both receiver levels copied before their joint read | 1/2 | 1/4 |
| Joint comparison and discharge parked | 1/2 | 0 |
| Both taps parked | 0 | 0 |

When both taps report plus and one rung arrives, the two possible origins interfere at the joint reader. Copying the source label removes that interference. The other tap words carrying energy each identify its origin. The simulated 99% bounds for a raised weight span [0.3715, 0.3780] for the coherent link and [0.2472, 0.2531] for the copied link across the stations. Every output has one rung in the donors, receivers and weight together. The pairing determines which load can receive **an extra 1/8 rung per admitted pair** on this apparatus. A measurement of net native work needs the switch and reset costs on the same preparation. A string tension also needs identified colour endpoints and an independently measured change of separation. [Two-receiver instrument](two_receivers.py) · [Signs, residuals and weight counts](two_receivers.json) · [Finite work balance](../../observer_atlas/smart_batch/ObserverComparisons.lean)

Replay from the repository root with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_atlas.smart_batch.compare 22`.

## The transported pair and the cost of reading its signs

On the original four-move route, keep the upper cold-receiver event before reading either endpoint tag. On every arrival word and either sign of both contacts, the upper event requires two exchanges. Center port 1 then holds the near half of the enrolled pair, source-cell port 11 holds its partner, and source-cell port 2 is in its lowest work level. The acquisition verifies this amplitude on all three incoming levels, for the coherent pair and its copied control, including the phase on the cold port. Parking the original gateway gives zero upper events. [Finite upper-event identity](OccupiedLink.lean) · [Transport and switch acquisition](transported_discharge.py)

This prepares a cold receiver at the very gateway used by the transported pair. Tap center port 1 back into that receiver at port 2 and tap port 11 into a fresh cold receiver at 4. The receivers meet on the actual 2–4 seam. Use the same one-rung selector on their joint exchange sign. The acquisition draws fresh copies before either incompatible endpoint tag is measured. Each station retains all $2^{42}$ starts per arm and the 64 successful route, gateway and meter words. The upper event occurs on **2.06224 per million starts** with either link preparation. Given that event the coherent pair raises the weight on **3/8** and the copied pair on **1/4**. The two collectors together recover one half rung in either case. Unconditionally this gives about **0.77334 and 0.51556 raised weights per million original starts**, respectively. The original upper event and the selective work read belong to the same transported preparation.

Each of the three added comparisons writes a negative sign by borrowing one rung from a separate supply. Compare returning that rung to the supply on reset with depositing it in a separate dump. Per upper event the coherent pair draws **7/8** sign rungs and the copied pair **3/4** before reset. With recovery the supply returns to its initial reading on every sign word. With dumping, each extra negative costs the difference in the supply reading. The [finite payout identity](../../observer_atlas/smart_batch/ObserverComparisons.lean) gives a coherent-minus-copied difference of one eighth of the weight spacing less one eighth of the switch spacing when dumping. Separate Ramsey counts calibrate the weight rung at about 0.33630 radians and the switch rung at about 0.28560 radians per shared clock period. The coherent-minus-copied weight gain, less the sign supply draw, lies in **[0.04126, 0.04285]** with recovery and **[0.00389, 0.00869]** with dumping. These envelopes cover both simulated stations and propagate the count and clock intervals, with at least 98% joint coverage by the union bound. The selector, pointer and reset are supplied devices. The comparison qualifies their incremental payout on equally energetic prepared pairs at this one separation. Complete work on a colour source also depends on its preparation, the mechanism implementing extraction, and how the work changes with independently measured separation. [Original-start counts, clock banks and costs](two_receivers.json)

## Observer preparations and shared records

Use the original face at ports 1, 5 and 9 and its four-move route to center port 1. The original partner stays at port 5. On arrival, re-enroll the vacated source-side gateway port 2 with a sector-one stock. Prepare it and the reference at port 11 in levels 0 and 1 of the work clock. A native retained minus on their zero-turn seam prepares a rank-two singlet, with one-half acceptance. The reference observer's calibrated frame reads this as a two-line trace pair. The source-side work receiver at port 3 starts independently in level 0. The actual port-2 to port-3 setting has four minuses in its sweep-48 sign bank. It determines the work clock's three equally spaced lines. The marked rotation on the reciprocal gateway itself is the identity at its recorded setting. [Archive source and route](../collective_link/README.md) · [Exact booked operations and level calibrations](measure.py)

The occupied gateway and the cold receiver each retain both native signs. All three endpoint observers then record matched-basis tags on the same starts as the work level. The raw receipt keeps the face refusals, route stays, refused link-preparation signs and all three work levels. The highest receiver level occurs on about **2.06 per million original starts** in the occupied arm after summing the arrival words and the two new signs. Both seeded stations resolve the result separately by sign. Bounds in the table enclose the simultaneous 99% counting intervals over the full signed cohorts.

| Preparation and selected record | Fidelity with original partner | Fidelity with the link record |
| --- | ---: | ---: |
| Gateway parked, all cold-receiver records | 0.33709 [0.33610, 0.33806] | — |
| Occupied gateway, receiver level 2 | [0.11889, 0.14591] | 2/3 [0.65699, 0.67646] |
| Same held occupations, link's level copied, receiver level 2 | [0.11876, 0.14591] | 1/3 [0.32372, 0.34287] |
| Original face addresses copied, coherent link, receiver level 2 | [0.10177, 0.12493] | 2/3 [0.65914, 0.67391] |

The four same-tag rates give the Bell fidelity by the existing finite detector identity. Every coherent-link level-2 cohort exceeds the separability limit of 1/3. The witness also survives copying the original face addresses. Its source is the independently prepared two-line link pair. The gateway-parked arm preserves the original partner witness and has zero level-2 readings. [Four-basis detector proof](../../stock_transport/Transport.lean) · [Independent count reduction](test_interacting_link_records.py)

## Why the pairing and energy transfer coincide

The retained gateway booking has amplitudes (I/2) and (sS/2). The near stock of the enrolled link has no upper-level amplitude. A cold receiver reading 2 certifies an exchange on its own seam, so the stock at port 2 must have carried level 2 after the gateway. That level can come only from the arriving mark. Consequently the no-exchange gateway term vanishes on this event. The surviving two-contact amplitude is (st/4), up to the common clock phase, times the tensor product of the arriving mark's level-2 projection and the original link pair now shared by the center and port 11. This identity holds for arbitrary correlations with the original partner and third face stock. The conditioned mark is then independent of the original partner. Two shared levels in the matched three-label basis give trace fidelity (2/3). Copying their labels before the gateway yields the classical mixture and reduces that fidelity to (1/3). [Finite herald and local-marginal identities](OccupiedLink.lean)

The independent donor-to-receiver calibration reads a source drop and a receiver gain of the same rung count. For each of the three prepared donor levels the full six-level calculation verifies conservation on the common marked clock. Ramsey calibration of the upper rung puts the recovered energy per selected level-2 event in **[0.67209, 0.67309] radians per clock comparison period**. On all completed work reads the occupied gateway raises the mean receiver gain from **1/4 to 3/8 rungs** relative to parking it. The count-derived increase lies in **[0.12468, 0.12533] rungs**. The arriving mark supplies the extra energy. Its mean incoming occupation is one, and the independently prepared near stock has mean occupation one half. Pooling the gateway signs averages those two means at port 2. The cold comparison transfers half that mean to the receiver.

The coherent and copied-link preparations have the same local near-stock marginal. Each matched sign and route word therefore has the same work distribution in both arms. The two-station difference in pooled mean work is bounded by **[−0.00032, 0.00036] rungs** from the counts and is exactly zero in the finite instrument. This leaves a specific open premise for OW-22. The two-receiver continuation resolves a selective work transfer on the transported center pair and meters the sign register on the same starts. A relaxed separation law would then require the same construction at independently measured distances. [Finite Gauss and work premises](../../../../../../paper/tex_fragments/NATIVE_QUANTUM_GAUSS.tex)

The experiment uses an archive-derived release, separately staged link stocks, and seeded samples of the finite detector laws. The switch recovers its own separate sign rungs on the same accepted starts.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.interacting_link.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_22/interacting_link
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_22/interacting_link/OccupiedLink.lean)
~~~
