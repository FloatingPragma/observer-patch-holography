# Native battery work on the transported pair at two echo ranges

Two simulated stations resolved a coherent-pair battery gain at both placements. Each complete return gives a one-rung rise with probability **3/32** on the coherent pair and **1/16** on the copied pair. The calibrated battery is a third cold stock. Its energy changes through a retained native exchange rather than the two-level selector used in the separate work comparison. Returning the sign rungs preserves the coherent-pair gain. Dumping them makes the coherent-minus-copied battery payout negative at both ranges. [Frozen design](DESIGN.md) · [Counts and clocks](records.json)

## Independent range and held preparation

Start with the same sweep-48 source and occupied-gateway upper event. The upper cold read fixes the two transported endpoints at center port 1 and source port 11. The probability of this event is 2.06224 per million original starts, unchanged by copying the link level. The primary run and the parked gateway have the same route up to that comparison. Both stations give zero upper events when the gateway is parked. On separate copies, the key held by the source reference returns through the actual reciprocal gateway in two half-return ticks. The farther placement at center port 9 gives three half-return ticks. All eight reciprocal banks returned 1,022–1,024 correct keys per 1,024 starts and zero wrong keys. The four cut banks returned only erasures. Nongateway endpoints require an internal contact on the way to the gateway. The registered port incidences give shortest paths matching the observed ticks. The range unit is one commissioned relay tick. Relating it to spatial length would require an independent rod transfer. [Archive and reciprocal-gateway verification](../collective_link/measure.py) · [Keyed comparison](../../row_20/independent_rod/measure.py)

Move the center mark between ports 1 and 9 on the first eligible zero-turn appointment after sweep 48, archived at sweep 54. Hold the repeat preparation in isolation between the commissioned bookings. A clear host is supplied at port 9. The verified retained sign and location read has four equiprobable outcomes on every marked–clear product in the clock basis and acts by the same scalar on the marked orbital within each address and sign branch. Returns preserve the pair amplitudes on all those branches, including the copied control. With at most three offers per direction, outward admission is 7/8 and completed admission is **49/64**. The record retains both kinds of refusal separately. A failed return leaves the pair's rung in its donor address. [Finite return and balance proof](RangedExtraction.lean)

## Separate work readings before reunion

On independent herald repeats at each range, the center and source each tap the held donor into a separate cold clock stock and read their local donor, store and comparison sign. Port 1–9 supplies the center tap in either direction. Port 11–4 supplies the source tap. The far run includes outward refusals. Each accepted coherent and copied pair gives exactly one total matter rung, with half a rung reaching the two stores on average. The complete signed table is identical for the two preparations because each tap preserves its own local total. The all-cold arm gives zero at both sites. The prepared two-rung center control gives one full rung to the stores on average at each placement. These readings establish the absence of a connected excess in the tested additive clock ledger while the pair is held apart. [Held calorimeter](held_calorimetry.py) · [Signed local work tables](records.json)

## What the battery and switch observers recover

After returning the near half, repeat the two cold taps at source ports 2 and 4. The antisymmetric joint-minus record leaves exactly one rung in their two stocks, with equal probability at either stock. One zero-turn native exchange between ports 2 and 6 gives a one-quarter probability of sending this rung to the cold battery at port 6. Every output, including each refused return, has exactly one rung summed across the original material, both collectors and the battery. The run retains the battery-off arm and every negative sign. The two clock calibrations give approximately 0.33630 radians per comparison period for the matter rung and 0.28560 for a separately supplied sign register. [Discharge instrument and verified transition laws](__main__.py)

| Comparison | 2 half-return ticks | 3 half-return ticks |
| --- | ---: | ---: |
| Completed returns per upper event | 1 | 49/64 |
| Coherent minus copied battery probability per completed return | 1/32 | 1/32 |
| Coherent minus copied battery probability per upper event | 1/32 | 49/2048 |
| Coherent minus copied battery gain after recovering signs, radians per period per upper event | [0.00987, 0.01119] | [0.00736, 0.00875] |
| Coherent minus copied battery gain after dumping signs, same units | [−0.04043, −0.02793] | [−0.03252, −0.01998] |

Each station draws from the same finite record laws on (2^{42}) simulated original starts per arm. The receipt keeps all original refusals, each of 64 route and herald sign prefixes, transport failures, donor and receiver residues, and each signed battery outcome. The simulated far-minus-near conditional battery differences lie between **−0.00425 and +0.00417 rungs** across the two stations. The bounds combine the simultaneous count family and independently calibrated clock intervals with at least 98% joint coverage. The exact conditional difference is zero. The longer route lowers the unconditioned battery gain by its observed refusal rate. The supplied sign pointer returns its rung to the reserve or writes it to a dump on every negative. One path-level difference is exact: with dumping, the extra one thirty-second matter rung at the near setting draws an extra five thirty-seconds sign rungs. This fixes the sign of the measured battery-minus-switch difference.

This closes the precursor that the measured pairing changes work delivered to a cold stock through a native resonant contact on the prepared transported pair. The fixed matter total bounds the controlled battery and residual ledger on both paths. A buildup of interaction energy while holding identified colour charges apart would require reading complete preparation and relaxation work at independently calibrated spatial lengths. The joint battery reads after reunion, while the two local stores retain the readout of the held pair.

From the repository root, check the receipt with

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.ranged_extraction
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_22/ranged_extraction/RangedExtraction.lean)
~~~
