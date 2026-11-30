# The occupied gateway changes the pairing on a recorded work event

On the same sweep-48 release, the center receiver shares an entanglement witness with the separately enrolled link reference whenever the cold receiver records its highest clock level. This holds for all 16 arrival sign words and both signs of the two new contacts. The cold receiver acquires two calibrated rungs on those trials. Copying the link's level label removes the pairing witness while preserving the complete work distribution. [Design](DESIGN.md) · [Same-start observer records](records.json.gz)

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

The coherent and copied-link preparations have the same local near-stock marginal. Each matched sign and route word therefore has the same work distribution in both arms. The two-station difference in pooled mean work is bounded by **[−0.00032, 0.00036] rungs** from the counts and is exactly zero in the finite instrument. This leaves a specific open premise for OW-22. A work receiver with joint access to both link ends must detect a recoverable excess tied to the pairing after accounting for the supplied material energy. A relaxed separation law would then require the same construction at independently measured distances. [Finite Gauss and work premises](../../../../../../paper/tex_fragments/NATIVE_QUANTUM_GAUSS.tex)

The experiment uses an archive-derived release, separately staged link stocks, and seeded samples of the finite detector laws. The switch recovers its own separate sign rungs on the same accepted starts.

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.interacting_link.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_22/interacting_link
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_22/interacting_link/OccupiedLink.lean)
~~~
