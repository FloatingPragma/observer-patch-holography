# Repair law archive

[Current laws](../candidate_laws/README.md) · [Source inventory](manifest.json) · [Historical evidence and six-law audit](EVIDENCE.md)

The 38 laws and one comparison audit in the inventory preserve the experiments behind the current choices. Each page explains the update rule, the observer comparison, the result and the limitation. Archiving records a research decision. A failed test applies to its stated preparation and detector.

## Earlier experiments retained for reproduction

The five packages in the table, [Janus and its experiments](#janus-and-its-experiments), [Rays](#rays-marked-laps), [Return Vote](#return-vote), [Double Check](#double-check), [Spindle Projection](#spindle-projection) and [Spindle Contest](#spindle-contest) include source, tests, measurements and scorecards. Their original Python imports work through [the compatibility path](../candidate_laws/__init__.py). The [earlier layout of the five](https://github.com/FloatingPragma/observer-patch-holography/tree/e3639d14469daeb1801a6cff83923950168ae26f/model/candidate_laws) preserves the original file paths and bytes for historical receipts. The 38-law source inventory below covers a separate collection.

| Law | What the observers compared | What remains open |
|---|---|---|
| [Unison](unison/README.md) · [Scorecard](unison/SCORECARD.md) | Neighbours compare two readings on each seam as they balance their loads. A long-wave model predicted later readings at home 0. | The clock and coherent memory are supplied. The [round trip tests](unison/round_screen/README.md) constrain the geometric interpretation. |
| [Duet](duet/README.md) · [Scorecard](duet/SCORECARD.md) | Two ready homes advance their hands together. A [closed route](duet/openwave/frames/CHART.md#transport-is-a-separate-prediction) tests the transport inferred from local turns. | The detector supplies the Born probabilities and the change after each outcome. |
| [Folio](folio/README.md) · [Scorecard](folio/SCORECARD.md) | Four approvals move a unit between accounts. A prepared imbalance changed the relative clock readings across the allowed alignments. | A fixed network with changing waits explains the same differences. |
| [Interval Echo](interval_echo/README.md) · [Scorecard](interval_echo/SCORECARD.md) | A memory on each seam changes when loads are repaired. The [union experiment](../experiments/interval_echo_consensus/inventory_effects/README.md#L32) compared combined outcomes. | The test supplies trace weights. The existing OpenWave baseline keeps its original scope. |
| [Mamenas–Visser](mamenas_visser/README.md) · [Scorecard](mamenas_visser/SCORECARD.md) | A port records a sector while a phase turns within it. The [port experiment](../experiments/mamenas_visser_family_measurements/gauge_symmetry/README.md#L13) resolved twelve response directions. | That resolution required an extra reference. |

### Janus and its experiments

[Janus](janus/README.md) · [Scorecard](janus/SCORECARD.md) · [Rule](janus/SPEC.md) · [Stored runs](janus/records/results.json) · [Layout before the move](https://github.com/FloatingPragma/observer-patch-holography/tree/f2babf681c9bb79dfd5910b22fa8709bda09195b/model/candidate_laws)

Archived on 29 December 2026, when level-indexed repair became the OPH reference repair law. The Janus package and the fourteen experiments built on it moved here from `model/candidate_laws` with their source, tests, records and scorecards. Their original Python imports work through [the compatibility path](../candidate_laws/__init__.py). The tests of these packages run locally and are outside continuous integration.

Janus was the reference candidate before level-indexed repair. One neighbour asks for a direction. The other checks its previous direction and the request against one private reference direction and sends both signs, and the questioner confirms or reverses the request. A qubit predicts the full new page on the twelve directions. A [direct calculation](janus/DIRECT.md) recovers the same signed journals as local repair. The [order and field tests](janus/FIELDS.md) give a curved 3+1D realization of the finite order and a classical field of arriving records. Early neighbour memory, the full quantum measurement rule and an excitation that moves after release remain open. [Scorecard](janus/SCORECARD.md)

To settle the four stored runs again in three orders of ready work and compare every book, clock and received seal, or to export one home's records, run from the repository root:

```sh
python -m model.archived_laws.janus.replay
python -m model run janus --level 0 --seed 321 --observer 6
```

#### Experiments on Janus

[Janus Exchange](janus_exchange/README.md) tests whether the next answer can move to another home after release. [Janus Pair](janus_pair/README.md) preserves one comparison through changes of question. [The price of protection](janus_pair/MIXTURE.md) is that a joint detector distinguishes preparations that give identical single replies. The protected sign has a classical transport law. Particle identity and proper duration remain open.

[The winding test](janus/WINDING.md) asks what the earlier reference law itself predicts. Eight observers identify the contact where two windings change. Their records admit different numbers of zeros between the two readings. The [four-author comparison](janus/BLOCK.md) tests what a complete journal can reveal about a joint preparation.

Three experimental rules change the answer or the memory it leaves. [Janus Balance](janus_balance/README.md) implements a joint question that the sharp rule cannot ask. [Janus Retain](janus_retain/README.md) tests how much of an input survives a partial answer. [Janus Transport](janus_transport/README.md) keeps a second response on every branch and gives exactly ten return orientations on native questions. Each has its own scorecard. No combination of their results establishes a clock or a particle on the earlier reference law.

[Janus Echo](janus_echo/README.md) uses local disagreement to orient three replies. Disjoint patches recover a hidden sign and compare [field phases](janus_echo/CLOCK.md). These periods have no calibration as proper time. [Scorecard](janus_echo/SCORECARD.md)

[Janus Carry](janus_carry/README.md) tests how an earlier disagreement changes a later signal. On a prepared screen four observers each receive a response earlier after a release at the preceding sender than after a separate release at the following one. For this detector the order excludes a reciprocal travel law with fixed endpoint delays. A relay with memory explains the records. [Scorecard](janus_carry/SCORECARD.md)

[Janus Interval](janus_interval/README.md) asks whether a disagreement can change two readings of duration together. A local change of questions gives the exact response of two short intervals in one long one. [Disjoint patches](janus_interval/PATCHES.md) can locate two releases from their turns. The settings explain the rate change. Proper time remains open. [Scorecard](janus_interval/SCORECARD.md)

[Janus Recall](janus_recall/README.md) tests how much one missing observer leaves in other books. [Janus Crossing](janus_crossing/README.md) changes the response by comparing two channels. A decoder fixed on single launches reads both launch signs from the books of [two receivers](janus_crossing/REGION.md) taken together. Each book alone is blind to both. If the share of sorted records is read as a relative area, the entropy of that joint reading scales like the leading statistical area term at three sorting depths by construction. The next term breaks the common calibration for sufficiently small balls. A physical area remains open. [Recall scorecard](janus_recall/SCORECARD.md) · [Crossing scorecard](janus_crossing/SCORECARD.md)

[Janus Cadence](janus_cadence/README.md) tests whether two field readings can slow together. They can on a prepared patch. Repeating the same samples at different rates fails on [overlapping patches](janus_cadence/OVERLAP.md) for a general launch. Three controlled comparisons let a sender separate a contact response from a detector wait. The extra count occurs after the packet arrives. Proper duration is open. [Scorecard](janus_cadence/SCORECARD.md)

The [Janus directional comparison](janus/split_reader/README.md) tests which answers an observer can predict from deliveries. [Janus Turn](janus_turn/README.md) tests what survives to a later reply. [Janus Scatter](janus_scatter/README.md) keeps a reversible sign record. In its [alternating control](janus_scatter/alternating/README.md) two groups predict six more arrivals from the first six. The signal travels over contacts. Physical distance, duration and particle identity remain open. [Turn scorecard](janus_turn/SCORECARD.md) · [Scatter scorecard](janus_scatter/SCORECARD.md)

[Janus Normals](janus_normals/README.md) tests whether home 8 can distinguish a reversal at home 0 from a measurement halfway through the exchange. The returned pages show a loss of contrast after the measurement. The orientation is supplied and elapsed time remains open. [Scorecard](janus_normals/SCORECARD.md)

### Unison Spindle and Unison Loom

[Spindle](unison_spindle/README.md) · [Spindle scorecard](unison_spindle/SCORECARD.md) · [Loom](unison_loom/README.md) · [Loom scorecard](unison_loom/SCORECARD.md) · [Theorem and evidence table](unison_spindle/CHAIN.md)

Archived on 24 December 2026, when [Janus](janus/README.md) became the reference repair law. Spindle samples the probabilities of its five-level hand from a supplied quantum readout, and the load it repairs ignores the field it records. Its scorecard leaves free matter motion and its relation to the gauge and gravitational readings open. Every result on the two pages belongs to these laws and their stored spheres. None of them is a result of the repair law.

Neighbours balance loads of zero, one or two units across each seam. On Spindle a fair coin made of two noisy readings of one field component settles an odd unit, and every home carries a five-level hand that it reads when its load changes. Loom differs only in the free turn of that hand and serves as its control. Eight settled spheres of 80 and 320 homes are stored with their [manifest](unison_spindle/manifest.json), and `python -m pytest model/archived_laws/unison_spindle` settles them again. The pages record a vacancy that observers follow over three active writes, field readings that distinguish a transfer from its removal, and a closed route that restores every load while the recorded field can draw unbounded work. The Collider's kernel and the Universes runs reproduce Spindle.

### Return Vote

[Law](return_vote/README.md) · [Scorecard](return_vote/SCORECARD.md) · [Original release](https://github.com/FloatingPragma/observer-patch-holography/tree/3341aed7f95614df7cb30467a2765583c32fd956/model/candidate_laws/return_vote)

Two proposals choose a port and two signs at each directed contact. Votes travel around a corner, reversing on a disagreement. A reversal on return or a tied total restarts the corner. The resulting agreement, calibrated continuous response and constrained entropy minimum are documented on 20 and 80 homes. The [pentagon test](return_vote/QUANTUM.md) separates a new sharp measurement from any reading of the completed journal. [Fold](fold/README.md) retains the directions needed to compare different settings, at the cost of supplying a preparation and measurement schedule. These candidates have separate evidence.

#### Experiments on the pentagon measurement

The [ordinary forecast](return_vote/corner_spectrum/README.md) predicts the fifth word from the first two. [Return Probe](return_probe/README.md) changes the last measurement and tests which information survives a coarse answer. [Return Chord](return_chord/README.md) changes the actuator coefficient and asks whether the last word can identify a number of returns. Both experiments require additional equipment. The final law remains open.

[Return Probe scorecard](return_probe/SCORECARD.md) · [Return Chord scorecard](return_chord/SCORECARD.md)

### Rays marked laps

[Rays](rays/README.md) · [Scorecard](rays/SCORECARD.md) · [Original package at 623258c91](https://github.com/FloatingPragma/observer-patch-holography/tree/623258c9190d10299685591c4bedaacc00e8ff14/model/candidate_laws/rays) · [Replay and Lean checks](rays/README.md#reproduce)

On a prescribed lap around a vertex, two neighbours select the proposal with the larger absolute projection on the question axis. They agree on a word and pass twelve signs to the next contact, which uses one and replaces the pattern. On the 0, 1, 0 return, observers 9 and 36 can compare the endpoints before the middle answer arrives. The predicted agreement is three in five. Reusing the original pattern gives certainty. The [measured returns](rays/records/returns.json) and [entropy proof](rays/A3.md) preserve this distinction on the marked protocol with its declared crossing reference.

Rays provides a comparison for [Return Vote](return_vote/README.md). The marked preparation supplies the questions and starting contacts. With one input and only the twelve successor directions, a detector blind to the opening label [cannot realize every required quantum measurement](rays/EFFECTS.md). The [causal orders](rays/geometry/CAUSET.md) admit both 2+1D and 3+1D fits.

### Hinge

[Law](hinge/README.md) · [Scorecard](hinge/SCORECARD.md) · [Larger screens](hinge/SPHERES.md)

Archived on 24 December 2026. Local repair clears every failed corner vote, so a settled sphere keeps no defect, and the free wave that follows spreads: [no core of the signal translates](hinge/packet_clock/MOTION.md) on the regular part of the screen, and the waves that stay are [fixed to the twelve five-cell corners](hinge/SPHERES.md). No excitation that moves after release has been shown on Hinge or on the six experiments below. Their records and proofs keep their stated scope.

[Hinge](hinge/README.md) keeps one sign on every link between neighbouring cells. Local repair settles the vote of every corner, each repair leaves a count, and the counts start a reversible wave. A signed check between two cells gives the probabilities of quantum measurement on the tested questions; that check is a rule of the law and has not been derived from the repair. The settlement and the wave run on screens up to millions of cells. The vote of a six-cell corner is undecided and changes the wave. A particle that moves after release, calibrated time and a source of gravity are open. [Scorecard](hinge/SCORECARD.md) · [Larger screens](hinge/SPHERES.md)

[Hinge Return](hinge_return/README.md) tests one change to the free wave. Each reversal leaves a word at the home. Neighbours recover a delayed response even with one faulty report. The delay depends on the signal, so it cannot by itself calibrate elapsed time. [Experiment scorecard](hinge_return/SCORECARD.md)

[Hinge Turn](hinge_turn/README.md) retains two lane differences in cyclic order. Two observer groups predict later readings in two separate regions. Four smooth frequency minima appear in the prepared field. Their curvature disagrees with using the same speed as the signal through zero. [Experiment scorecard](hinge_turn/SCORECARD.md)

[Hinge Corners](hinge_corners/README.md) exchanges the readings of the three corners across a side. The same spatial comparison predicts sums and differences on regular patches. The lowest contrast frequency is visible on three spheres. Its spatial profile stays fixed. [Experiment scorecard](hinge_corners/SCORECARD.md)

[Hinge Pairs](hinge_pairs/README.md) keeps two words per repair at each corner. One coefficient predicts both local and travelling signals. A single home reads two phases whose rates change by different factors. [Spatial comparisons](hinge_pairs/BALANCE.md) separate two patterns with equal frequencies. [Distant receivers](hinge_pairs/REMOTE.md) predict a threshold whose [phase slope](hinge_pairs/SPEED.md) differs from that of the sum. In a [survey of switches](hinge_pairs/SURVEY.md) the two panels recover the same placement frequencies. Their three-dimensional mean position loses information. [Six internal numbers](hinge_pairs/MEMORY.md) per home suffice for the packet replies. [Experiment scorecard](hinge_pairs/SCORECARD.md)

[Hinge Ratio](hinge_ratio/README.md) lets a passing signal change how much of a second signal gets through. Earlier transfers predict the delayed response. The [retained fraction](hinge_ratio/PROBE.md) can fall even as the transmission falls. A [local clock](hinge_ratio/PATCH.md) times the first change. With [one switch among 126](hinge_ratio/FRONT.md), home 63 reads the arrival from its own records and identifies 124 sources at the first alarm. In a rotated follow-up, a later reading resolves the other two. [Experiment scorecard](hinge_ratio/SCORECARD.md)

[Hinge Votes](hinge_votes/README.md) keeps the initial vote at each corner. At home 192 a sum and a difference each [place fourteen more reports](hinge_votes/PHASES.md) after two calibration reports. [Separate homes](hinge_votes/CONTACT.md) agree on a return interval in local readings. [First arrivals](hinge_votes/RAYS.md) follow a six-direction surface rule. [Separate clocks](hinge_votes/RELAY.md) place the later wave despite loss of the local phases. On ordinary openings [two measurements](hinge_votes/BALANCE.md) agree on how the local response changes. On a prepared patch the [first spread](hinge_votes/TRACER.md) gives a contact range and a change of load. Across the sphere the [signs tolerate fewer errors](hinge_votes/CORRECTION.md) than the corner votes. [Experiment scorecard](hinge_votes/SCORECARD.md)

### Fold

[Law](fold/README.md) · [Scorecard](fold/SCORECARD.md) · [Measurements](fold/EXPERIMENTS.md)

Archived on 24 December 2026. Fold answers registered questions on a prepared apparatus. Its scorecard leaves particles, currents and free evolution open: no localized excitation has been followed through unscheduled motion. Janus reuses its marked frames and installed actuator through the original import path.

[Fold](fold/README.md) makes a shared sign from two random lines. Earlier comparisons constrain what the same observers can answer next. On two seams they can jointly read two parities that a randomized choice of separate final readings cannot reproduce. The experiment supplies the preparation and the settings. [Scorecard](fold/SCORECARD.md) · [Measurements](fold/EXPERIMENTS.md) · [Lean proofs](fold/lean/README.md)

### Double Check

[Law](double_check/README.md) · [Scorecard](double_check/SCORECARD.md) · [Receipts](double_check/records/receipts.json) · [Settled runs](double_check/records/settled.json)

Double Check reads the repair law as error correction on the holographic screen. Each side between two homes holds one sign that can be asked three ways. Corner checks and home checks act in any order, and a failed check is tried again. Local repair reaches global consensus on every sphere tried, from 20 to 81,920 homes. The settled sphere holds nothing that can move. Every move of a failed check follows a check that reads it, and every settled patch has a flat spectrum, so the records carry no wave, no clock and no entropy response to matter. The law answers three of the fifteen half-turns of the cell.

### Spindle Projection

[Experiment](spindle_projection/README.md) · [Scorecard](spindle_projection/SCORECARD.md) · [Wait test](spindle_projection/WAIT.md) · [Original release](https://github.com/FloatingPragma/observer-patch-holography/tree/5e5642ef08fb95c30c357bba9e649cfecbde0f24/model/candidate_laws/spindle_projection)

A memory experiment on [Unison Spindle](../archived_laws/unison_spindle/README.md). Spindle Projection keeps the measured component of a travelling hand. Later signs distinguish it from a fixed replacement at each receiving address. The wait test separates turning between reads from turning only on a read, even with an unknown output at the first positive. The experiment supplies the sharp measurement and its update. Spindle's [crossing phase](../archived_laws/unison_spindle/crossing_phase/README.md) reads the ordinary arms of this experiment through the original import path.

### Spindle Contest

[Experiment](spindle_contest/README.md) · [Scorecard](spindle_contest/SCORECARD.md) · [Ideal comparison](spindle_contest/DERIVATION.md) · [Original release](https://github.com/FloatingPragma/observer-patch-holography/tree/992b190e79bb71655d3146bf7c205d8cce161550/model/candidate_laws/spindle_contest)

Two proposals compete in the span of a hand and its reflection. The ideal comparison gives both the sign probabilities and the surviving component. The executed detector assumes a complex register and two settings. Run its modules through the original import path `model.candidate_laws.spindle_contest`. Its measurement and clock readers reach Spindle through that path.

## Find an experiment

| Law or audit | What to look for |
|---|---|
| [Accord](accord/README.md) | A transferred memory predicts ticks across the group, but the clocks disagree on the sign of a shift. |
| [Observer record audit of 18 December 2026](audit_20261218/README.md) | Compare forecasts made before the next report arrives with those made after it. |
| [Cadence](cadence/README.md) | Boundary size predicts mutual information on the tested cuts. |
| [Chime](chime/README.md) | Two receivers reconstruct the same field record after settlement. |
| [Chime II](chime_v2/README.md) | Recover the contact graph and test readings on another sphere. |
| [Hush](hush/README.md) | Distinguish a predicted vacuum correlation from the run length needed to measure it. |
| [Paired Seam](paired_seam/README.md) | Use one contact to calibrate loop readings on two different circuits. |
| [Phase Ledger](phase_ledger/README.md) | Reconstruct completed repairs from the phase record. |
| [Unison Anvil](unison_anvil/README.md) | Compare a pressure estimate with an independent reading of the weight. |
| [Unison Aperture](unison_aperture/README.md) | Test what a narrow detector can infer when memory is removed. |
| [Unison Balance](unison_balance/README.md) | Check whether recoil and a local intensity give the same charge. |
| [Unison Carry](unison_carry/README.md) | Track an excess to capture without assigning elapsed time to the route. |
| [Unison Clasp](unison_clasp/README.md) | Resolve opposite impulses on two powered routes. |
| [Unison Counterflow](unison_counterflow/README.md) | Test the same crossing with two different hand dynamics. |
| [Unison Crossing](unison_crossing/README.md) | Reverse the charge setting and compare received directions. |
| [Unison Duplex](unison_duplex/README.md) | Separate a move and a complete oscillation in the same current. |
| [Unison Dwell](unison_dwell/README.md) | Compare local clock variation and the cost of transfers. |
| [Unison Fold](unison_fold/README.md) | Look for the earliest change in a remote corner reading. |
| [Unison Induction](unison_induction/README.md) | Read the charge at launch and again at reception. |
| [Unison Knot](unison_knot/README.md) | Test what the detector settings and their independence allow one to infer. |
| [Unison Latch](unison_latch/README.md) | Check sign parity with and without a phase change. |
| [Unison Opposed](unison_opposed/README.md) | Compare sign predictions at fixed incoming link phases. |
| [Unison Pair](unison_pair/README.md) | Separate three beam readings and test which signal sets the range. |
| [Unison Pressure](unison_pressure/README.md) | Check address and clock changes on matched tracks. |
| [Unison Rail](unison_rail/README.md) | Estimate a weight from a pair of receivers. |
| [Unison Relay](unison_relay/README.md) | Test when a measured sign can redirect a departing load. |
| [Unison Reply](unison_reply/README.md) | Ask which earlier reports predict the next contacts. |
| [Unison Reserve](unison_reserve/README.md) | Check whether field payments preserve conditional fairness. |
| [Unison Return Field](unison_return_field/README.md) | Test one frequency against many return records. |
| [Unison Ring](unison_ring/README.md) | Bound the central electric cost while retaining the path statistics. |
| [Unison Rise](unison_rise/README.md) | Compare later arrivals against a calibration from one round trip. |
| [Unison Shuttle](unison_shuttle/README.md) | Track what remains in the record after a pair disappears. |
| [Unison Strip Relay](unison_strip_relay/README.md) | Check whether adjacency and unsigned counts already predict the readings. |
| [Unison Tally](unison_tally/README.md) | Predict final counters on held-out tracks. |
| [Unison Thread](unison_thread/README.md) | Compare a delayed phase measurement to erasure at the last moving contact. |
| [Unison Tide](unison_tide/README.md) | Predict positions and signs on fresh spheres. |
| [Unison Twin](unison_twin/README.md) | Compare a traveller's clock to a home clock using different time conventions. |
| [Unison Weave](unison_weave/README.md) | Test a carried phase against erasure at an earlier contact. |
| [Unison Work](unison_work/README.md) | Count failures as well as completed transfers when comparing signed work. |

## Replay the original numerical operations

The archived laws replay their sealed histories, outside CI, with the floating-point operations of the machine that wrote them.
Before the model tests, prepare a separate checkout with Node 22.14 or later available.

```sh
git clone --filter=blob:none --no-checkout https://github.com/muellerberndt/large-defect-collider.git temp/replay-collider
git -C temp/replay-collider sparse-checkout set docs/kernel
git -C temp/replay-collider checkout --detach 5e1371f8276a9b01989c3dbc855c178da660f31d
export OPH_REPLAY_KERNEL="$PWD/temp/replay-collider/docs/kernel"
```

The [archive arithmetic fixture](conftest.py) runs only where
the test module requests it. It verifies the [kernel digest](unison_loom/archive_math.py)
before starting Node. The Collider supplies the operation order of the original NumPy and
Accelerate build for port rotations, loop products and seam updates. In ordinary
[archived replays](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_shuttle/archive_draws.py),
NumPy and the Collider also draw the same normal errors from the same PCG64 state.
The final state must agree exactly. Only the logarithm in the normal tail can change
the accepted value. The replay rejects differences outside the tail or larger than
two units in the last place. It uses the original arithmetic for the entire draw,
without consulting any receipt. The controlled openings keep their own samplers.
Python runs the repair, records the outcomes and verifies the deliveries. With the variable unset
the same tests run with native NumPy. Different rounding can change later appointments,
the number of repairs and the seals. A native run with a different seal is a separate
history. Keep the original digests for comparison.

Four archived native receipt sets also pin the source files of the earlier
control law. The [receipt source identity check](unison_spindle/trial_booking.py)
recognizes the original native identities of `connection.py` and `law.py`
for their exact reviewed revisions after the portable replay adapter and
optional control inputs were added. The original and reviewed native
implementations return identical complete settlements for Level 0 seeds
1990001 and 202612220 and Level 1 seed 6092. All other revisions and files
use their actual SHA-256. The stored receipts
retain their original source identities and their complete content hashes.

One [archived replay fixture](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_latch/conftest.py)
also selects the original arithmetic for complete settlements with ordinary
and controlled draw streams. The [paired threshold replay](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_latch/light/reciprocal/conftest.py)
checks the independently calculated detector rays against their recorded
values within rounding tolerance and uses the exact recorded preparation
to reproduce the full receipt. Numeric reports compare floating-point
values within stated tolerances and keep the discrete comparisons exact.

## Recover the original files

The [source revision](https://github.com/FloatingPragma/observer-patch-holography/tree/4d3146a12941fea80086e9f89e8f69ee3890fb17/model/candidate_laws) contains the original code, tests, measurements and controls. The [inventory](manifest.json) gives the file count for each law. To replay an experiment with the original directory layout and dependencies, create a separate checkout from the repository root.

```sh
git worktree add --detach ../oph-law-replay 4d3146a12941fea80086e9f89e8f69ee3890fb17
```

The per-law pages link to the source for each experiment. The carriers, readers and controls that the replays import, among them [Chime](chime/README.md) and the [scalar channel](scalar_channel/carrier.py), sit in this folder beside the laws.

## Earlier archives

The [December 17 snapshot](https://github.com/FloatingPragma/observer-patch-holography/tree/archive-2026-12-17/model/candidate_laws) preserves earlier rules and the original test environment for [Interval Echo](interval_echo/README.md) and [Mamenas–Visser](mamenas_visser/README.md). [Reciprocal Seam](https://github.com/FloatingPragma/observer-patch-holography/tree/archive-reciprocal-seam-final-2026-12-18/model/candidate_laws) remains in its own historical snapshot.
