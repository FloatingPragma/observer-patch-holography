# Can a two-hop optical sign drive an absorber?

On the clear route from 7,961,444 through 7,961,449 to two exterior observers, parking one source turn changes both exterior sign banks on all 16 tested starts. A pickup controlled by these signs gains different amounts in the two replay arms. A separate local supply loses exactly the pickup gain on every booking. The two exterior material ports have identical calibrated level probabilities in the two arms. [Observer records and calibration counts](receipt.json) · [Archived topology and source selection](../photon_routes.md)

## The observers and comparisons

Start from each of the archived histories leading to sweeps 515, 545, …, 965. In the intervention arm only, omit the turn at donor port 8 on internal seam (8,9). Keep the other endpoint's turn and the comparison bank. Compare 20 consecutive bookings per start with both arms using the same draws and schedule. The two exterior contacts are 7,961,449/3 → 7,961,437/0 and 7,961,449/1 → 7,961,450/2. The replay verifies 24,720 original comparison bits and 2,400 original terminal bits at the ten archived dates. At each exterior contact the native turn is identity for all nine possible counts. The 16 intervention dates and the original route were chosen for the sign experiment. This work test takes that full cohort without selecting on the measured work or on which words changed. [Original byte ranges](../photon_routes_records.json) · [Prespecified sign comparison](../photon_routes_held_design.json)

The four observers separately calibrate a three-rung ruler on their first clear internal seam, at three minus signs among eight. The two adjacent gap readings at each observer measure the same finite clock interval. Using 524,288 simulated shots per quadrature, the eight gap estimates lie from 0.72855 to 0.73074 radians per reference turn, each with a simultaneous 99% half-width of 0.00785 radians. The exact model gap is 0.73001955 radians at every installation. The receiver's unmodified internal clock labels the end of each booking. The energy registers use the matched finite rung convention on separate material probes.

At the exterior observer, each negative sign actuates one local turn on a ground-state pickup and its own five-rung supply. An independent level measurement reads the supply after the turn. The finite calibration tests every one of the 256 eight-bit words. With the supply charged, a word with $k$ minus signs gives $k$ rungs of raw pickup gain and $k$ rungs of supply loss. With the supply in its ground level the pickup stays at zero. Copying the comparison word into a blank receiver reproduces the pickup and work records because the word is the actuator's sole input. The original archive records signs and terminal clicks. The pickup, supply, and reference preparations are supplied instruments on replay. [Finite energy-shell implementation](../../mass_calibration_leptons/bridge_work.py)

| Exterior observer | Paired bookings with different raw gain | Ordinary arm pickup gain / supply debit | Parked-source arm pickup gain / supply debit | Bookings with a changed gain after subtracting supply |
| --- | ---: | ---: | ---: | ---: |
| 7,961,437/0 | 114 of 320 | 812 / 812 | 794 / 794 | 0 |
| 7,961,450/2 | 114 of 320 | 897 / 897 | 946 / 946 | 0 |

Suppressing the adjacent receiver's side of the first gateway turn in both arms gives the same exterior sign words and conditional probabilities at all 640 matched bookings. The native comparison carries source information through that active turn to the antipodal exits. Both distant material ports have the same three rung probabilities under the ordinary and parked histories. The sign-triggered pickup gains measure energy supplied by their local reservoirs.

As a source-side check, prepare copies of each incoming donor port at its booked setting. Meter the donor's very turn omitted in the parked arm with a local work store and compare the entrance and exit material rungs. The probability of losing at least one rung is 0.03680–0.18524 across the 16 settings, with zero signed mean to the reported precision. On every losing branch the donor's local turn store gains the full loss. This diagnostic supplies a source work comparison at the original booking. The sharp source meter is on separate copies, since inserting it in the archived propagation changes the preparation seen by subsequent comparisons. The 16 starts are paired interventions on one run.

## A two-contact energy transfer control

Use the same source, adjacent owner and remote ports. Prepare a single rung at the source and ground references on the other ports. Retain the measured specimens at both external comparisons. Between comparisons, move the rung along clear paths 10→2→3 or 10→0→1 using the adjacent owner's rung ruler. The control supplies these local relays and matches the ordered rung bases across both comparisons. At the end the receiver reads its initially ground pickup, and the source reads whether it lost its rung. The comparison projectors commute with the total rung number, which closes the conservation premise of the finite unread comparison on this preparation. The counted sign branches also resolve direction. On each route, source loss and remote gain with no supply debit have probability 1/4 per prepared start. Each of four sign words contributes an unconditional 1/16. A ground-source blank and a disconnected final contact have zero probability for that joint arrival. [Finite retained comparison and its conservation premise](../../../../row_02/balanced_work/BookedWork.lean)

The sign response and the accounting on this instrument establish a source-dependent readout powered by a local supply. The prepared control shows how the same gain meter distinguishes a two-contact material arrival. A photon identification on the original process needs a source-linked gain under the ordinary instrument and a mode matched to the finite momentum, frequency and transverse premises. [Finite light-signal composition](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Replay from RER. The executable checks the saved calibration and paired observations.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.two_hop_work
```
