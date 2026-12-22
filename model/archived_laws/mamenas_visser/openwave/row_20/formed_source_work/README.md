# Work from an energy-tagged, freely formed source

The unmodified formed source on the level-202 return circuit has **one measured marked rung of mean excess energy** above cold at each of 16 held dates. The ordinary product turns deliver **zero reserve-corrected work** at every contact of the independently ranged path. A supplied matched-rung retained SWAP path delivers a mean **1/2 rung** at one offer and **1/128 rung** at seven offers. The receiver uses its own material and reserve readings with both endpoint reports withheld. [Design](DESIGN.md) · [Counts and archived custody](records.json)

## Read the formed source against an independent cold reference

The dated preparation is the actual material at row 7,961,447 port 10 before its ordinary final gateway turn. The enrolment checks 29,760 comparison bits and 2,880 terminal bits against the original archive. It replays the existing held dates with every ordinary formation operation enabled. Energy assay copies do not pass into the release comparator. Two independent banks of 262,144 assays per date read a mean between 0.99633 and 1.00328 marked rungs above cold, with simultaneous 99% half-width 0.01119. All 16 formed dates meet the preset energy-tag criterion. Every cold control is rejected as a source of excess energy, and the banks keep every zero-rung trial. The probabilities of a zero rung range from 0.05203 to 0.49994 across the held preparations. [Archive enrollment and reproduction](../../row_11/large_slice/boson_search/closed_return/README.md)

In the calibrated marked source chart the low and high rung lines are conjugate. Real formed material gives equal populations on the two lines. For a normalized three-rung read this equality forces exactly one rung in the mean without selecting a launch by its energy. The two outer rungs and the middle remain distinct assay outcomes. [Finite energy implication](FormedSourceWork.lean)

## What ordinary contacts deliver

Audit all nine posted-count classes at the directly adjacent pickup and along the seven-contact route to the held opposite port. The ordinary tests use fresh cold receivers in their registered local sectors, sharp material and local reserve meters at both ends, and the receiving rung as the metered material input to the next appointment. The two endpoint banks use the same posted-count histogram and report independently. Every recorded or allowed word satisfies `outgoing material + remaining reserve = incoming material + starting reserve`. This accounts for material changes at each of the four internal contacts and three gateways. Both passive crossings leave the local material reading unchanged.

The formed source changes a raw adjacent reading. At held appointment 515, the two stations record raw gains on 2.10–2.11% of formed releases and 3.25–3.31% of cold releases. One internal relay can reach a raw gain probability of about 25.66%, paid exactly by its own reserve. Subtracting local payment gives zero corrected work for every count, source choice and contact. The finite sum carries this conclusion through the full metered path. [Ordinary receiver identity](../ordinary_loop_pickup/OrdinaryPickup.lean) · [Path work balance](FormedSourceWork.lean)

## Transfer the calibrated heat on the supplied material path

The prior staged clear source reference reads about 0.730 radians per reference turn. The formed source is marked, with an independently measured gap close to 0.279 radians per reference turn. The calibration intervals are disjoint. Independent marked references on the four path owners agree at the latter gap. The supplied continuations align these marked charts and exchange equally numbered rungs through the retained SWAP outputs. A separate calibrated contact transfers excess material with probability 1/2 when both comparison outcomes contribute. Every intermediate starts cold, and the last pickup runs its dated local ordinary turn with an independent reserve. It reads the delivered rung by removing that turn's local payment. [Matched chart and contact calibrations](records.json) · [Retained path and sign-withholding theorem](../phase_even_work_pickup/SourceHeat.lean)

| Pickup | Independently booked half-return offers | Marker half-return mean outward / reciprocal | Mean corrected formed-source work across the two stations |
| --- | ---: | ---: | ---: |
| Row 7,961,450 port 8 | 1 | 2.00031 / 2.00568 | 0.500475 / 0.500373 rungs |
| Row 7,961,437 port 0 | 7 | 13.98643 / 13.99634 | 0.007777 / 0.007836 rungs |

Each station contributes 4,194,304 launches per arm and pickup. Both cold controls and every single-cut control give zero corrected arrivals. The phase-insensitive retained path carries the source's calibrated energy distribution with probability (2^{-h}) after (h) contacts, so its mean work is exactly (2^{-h}) marked rungs for this source. The work statistic requires only local material and reserve readings. [Independent key and marker meters](../relay_cut/README.md) · [Complete replay](records.json)

This closes the formed-source energy premise for this preparation and ties it to corrected receiver work on the supplied coupling. OW-20 remains Partial. Native delivery that carries corrected work, an elementary electric source identification, and a physical distance calibration remain open.

From the RER root, verify the receipt and finite implications.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.formed_source_work
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_20/formed_source_work/FormedSourceWork.lean)
```
