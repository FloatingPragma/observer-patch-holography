# Row 29 · Electromagnetic waves (Maxwell)

**Well-posed on observer records.** Official requirement ([OW-29](../../../../evaluation/openwave_criteria.json)):
"Recover Maxwell dynamics and measure transverse electromagnetic disturbances travelling at the limiting speed."
[All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`, Level 202 radius-7,904
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Row record: [row
29](../row_29/README.md). Simulator: [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider).

## The observation

Hertz (1887 to 1888) set a spark-gap sender and a loop receiver across a room. In front of a reflecting wall the
receiver sparks at nodes half a wavelength apart; a grid of parallel wires passes the signal in one orientation and
blocks it after a quarter turn; wavelength times frequency gives the speed that Fizeau and Foucault measured for light.
Crossed polarizers show the same two-fold transverse response of light, with nothing along the ray.

In an OPH universe a preparer books a charge around a closed circuit and returns it; this releases a source-free pulse
on the electric seams. Receivers at stations surveyed by a ranging observer read signed seam increments, each on its own
hand, and follow that one identified pulse. They compare: (a) the Gauss budget at every owner and a recurrence that
predicts held later readings from earlier ones; (b) for two independent launches at one ranged momentum, a response of
rank two across the line of sight and none along it; (c) the two-way time of the pulse over a surveyed baseline on one
clock, against that of every other channel. A journal delivery or a driven input is no free wave.

## The chain

1. **One public history.** `thm:confluence` ([flagship
   L976-982](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L976), journals
   [L1017-1033](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1017)), `prop:rs-journal`
   ([spacetime paper
   L762-772](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L762));
   Lean [`newman_unique_nf`](../../../../../Lean/ObserverPatchHolography/AbstractRewriting.lean#L97). Consumes journals
   with protected readings, a descending count and commuting appends. Gives each observer one complete journal under
   every maximal accepted schedule. **proved**; **measured**: eight dispatch orders, one set of journals ([flagship
   L1035-1037](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1035)).
2. **Charge continuity and Gauss on the seams.** `thm:finite-seam-continuity-ward-boundary` ([microphysics paper
   L880-900](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L880)); Lean
   [`sourced_maxwell_solvable_iff`](../../../../../Lean/Screen/SeamChargeContinuity.lean#L463),
   [`cuts_agree_iff`](../premises/choice_ledgers/SeamGain.lean). Consumes the seam rule E′ = E + Q′ − Q with gain one
   ([specification](../../SPEC.md#electric-seams), **declared**). Gives DE = ρ at every owner after every write; a field
   history with that constraint exists exactly for neutral loads that obey continuity. **proved**.
3. **The form of the field law.** `thm:maxwell-selection` ([flagship
   L2255-2264](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2255); microphysics paper
   `prop:local-maxwell-selection`,
   [L1980-1993](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1980); Lean
   [`localSourcedAction_gauge_invariant_iff`](../../../../../Lean/Screen/LocalFaceMaxwellAction.lean#L410)). Consumes a
   gauge-invariant, face-local, rotation-covariant quadratic action on the seam potentials of one cell. Gives
   S = const + (κ/2)‖CA‖² and, with Faraday, energy conservation and reversal, the pair Ḃ = −CE, Ė = (β/ε)CᵀB.
   **proved**. On the law the pair is a **declared** preparation, B′ = B − hCᵀE then E′ = E + hCB′ with h = 1/3 on a
   declared face chart ([specification](../../SPEC.md#electric-seams)), and the action is "an output that the law has to
   produce before the theorem applies to it" ([flagship
   L3002-3004](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3002)).
4. **Released pulses obey the Maxwell recurrence.** With all bookings stopped, E(n+1) − 2E(n) + E(n−1) = −h²CCᵀE(n) and
   DE = 0 through six free steps on Level 1 and Level 202 charts; first readings −1/9 at step 1 and +1/81 at step 2,
   zero with the curl off ([row 29 record](../row_29/README.md#what-the-receiving-observers-compare)). Three fixed seams
   identify all 207 registered preparations in 70 updates at threshold 1/9 ([receivers
   record](../row_29/WAVE_RECEIVERS.md#reading-the-circuit-with-limited-precision)), and neutral two-contact records
   predict all 3,504 held magnetic readings on two camera openings ([row 29
   record](../row_29/README.md#polarization-and-speed-on-the-level-202-screen)). **measured**.
5. **On the screen the wave is transverse, with one channel.** Every divergence-free reading at a nonzero momentum of
   the regular screen is one face mode (Lean
   [`every_transverse_reading_is_one_face_mode`](../row_29/TangentMode.lean#L18)), **proved**. The longitudinal fraction
   is at most R²/(24 − R²), at most 0.00123 percent over 74 measured momenta, and the limiting group speed squared is
   1/2 in the neutral range per reference interval squared ([row 29
   record](../row_29/README.md#how-close-is-the-screen-field-to-a-transverse-wave)), **measured**. A gauge field on a
   surface with two directions has one transverse polarization, **standard**: this counts the surface where the records
   are stored.
6. **Three directions for the observers.** `thm:rank-three` ([flagship
   L1262-1274](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1262); Lean
   [`portGram_eq_four_p3`](../../../../../Lean/Screen/PortGramRepairBand.lean#L54)): one cell's slow response has three
   independent directions, **proved**, and "the federation needs its own observation map" ([flagship
   L1295-1296](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1295)).
   `prop:effective-lorentzian` ([flagship
   L1477-1485](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1477); no Lean module) gives a
   smooth static description with three space directions for finite menus of readouts on a **declared** radial interval,
   **proved**; it is stated for a free scalar field.
7. **Two polarizations at one limiting speed in three directions.** `thm:seam-maxwell-continuum` ([microphysics paper
   L1705-1750](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1705); Lean
   [`exact_symbol_quadratic_error`](../../../../../Lean/Screen/SeamMaxwellContinuum.lean#L94),
   [`transverse_rank_two`](../../../../../Lean/Screen/LightSignalAdequacySurface.lean#L370)); gauge paper, theorem
   "Action-level modes"
   ([L1616-1626](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1616)).
   Consumes a supplied Euclidean domain with three directions, the complete equal-weight seam symbol (PR-20,
   Demonstrated), the oscillator lift (PR-21, a declared lift) and a frequency identification (PR-22, Partial). Gives
   two transverse components at every momentum, unit limiting speed and the error bound min{2, |t|a²r³/20} to the
   Maxwell group. **proved**; the rest is **standard** (Jackson, Classical Electrodynamics, chapter 7).
8. **The same field from the law's own records: open (first open link).** "Identifying those link and face records with
   the field of this theorem requires a common spatial refinement, an observer clock calibration and a current map for
   the instruments used" ([microphysics paper
   L1804-1807](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1804)). Two records are asked
   for. (a) A second independent transverse response of one receiver at one momentum. The exact test of this premise
   ([field directions](../premises/field_directions/README.md)): on gateway-only charts the three gateway readings of
   every owner sum to its charge reading, so the declared port-vector readout of a source-free pulse stays in the plane
   of its mouths (80 of 80 owners on Level 1, 320 of 320 on Level 2); a planted radial seam gives rank three at 36
   receivers. This stops that reader on gateway-only charts and decides nothing about polarizations. A three-arm opening
   transmits two independent contrasts (determinant 1/1162261467) and fails the common-momentum test ([row 29
   record](../row_29/README.md#can-two-signals-with-identical-speeds-be-different-polarizations)). (b) One limiting
   speed on an observer's clock and ruler. The exact test of this premise ([clock and
   ruler](../premises/clock_and_ruler/README.md)) gives an observer two ranges to each station and no bearing; a first
   receipt is a journal delivery, and the test identifies no signal and reads no limiting speed. On the declared field,
   directed tags reach squared speeds 3/4 and 9/16 against the wave's 1/2 on the one-exchange calendar, and booking on
   alternate appointments reverses the order ([row 29
   record](../row_29/README.md#is-the-wave-speed-the-limiting-signal-speed)). The race of the pulse against the journal
   receipt and a neutral stock on one hand ([signal race](../experiments/signal_race/README.md)) reads the long-wave
   band of a released pulse as one function of the chain range at 24 bearings on the Level 6 sphere with every gateway
   enrolled: 0.70 percent over 300 pairs at a 16-record carrier, with the lattice phase speed to 0.3 percent. The
   regular wiring supplies that roundness, and which channel returns first follows from declared calendar constants. On
   the registered enrollment no declared face chart gives the pulse as one function of range: on the declared ring chart
   A's released pulse changes no seam outside its own ring, a property of that chart. **measured**; **declared**: the
   face chart, the step, the calendar and the carrier.
   [Register](../../../../../docs/registers/OBSERVABLES.json): PR-53, PR-87 (Open), PR-160 (Partial).
9. **Matter as a receiver: open.** A material detector of the wave needs a seam value to change a matter record. For all
   49 ordered stock pairs a shift of the incoming electric word leaves the matter, amplitude and collar of every repair
   and exchange unchanged ([row 29 record](../row_29/README.md#is-the-wave-speed-the-limiting-signal-speed)),
   **measured**. The exact test of this premise ([seam field on matter](../premises/seam_field_on_matter/README.md))
   carries this to transports around a face under every face step with a word phase affine in the word. PR-161 (Open).

## The premises

- Electric seam field with gain one: declared; the exact test of this premise ([choice
  ledgers](../premises/choice_ledgers/README.md)) shows that each owner's Gauss comparison forces gain one.
- The face update, its chart and its step: a declared preparation ([specification](../../SPEC.md#electric-seams); PR-66,
  Demonstrated as a declared action). The step 1/3 is unstable on the enlarged 225-mode opening and stable at 1/4 ([row
  29 record](../row_29/README.md#can-two-signals-with-identical-speeds-be-different-polarizations)).
- PR-20, PR-21 (Demonstrated), PR-22 (Partial): the inputs of the modal Maxwell package. "Equal weighting of primitive
  seams and the rank-three cell response give no equality between that channel and the theorem's three-dimensional mode"
  ([row 29 record](../row_29/README.md#can-the-existing-oph-theorems-finish-the-row-on-this-law)).
- PR-53, PR-87 (Open), a frame and a third direction for the field: the field-directions test as in link 8; a second
  response of one receiver at one momentum: not yet shown.
- PR-160, PR-52 (Partial), clock and ruler on the same events: all 46 tripods reject a Euclidean ruler proportional to
  first-arrival delay ([receivers record](../row_29/WAVE_RECEIVERS.md#can-these-arrivals-serve-as-a-ruler)). In the
  ruler test the chain ruler fits a flat chart to 0.10 to 0.21 percent with every gateway enrolled, and both rulers miss
  one by 2 to 6 percent on average on the registered spheres, where the mean misfit alone does not tell a corner of the
  screen from a large face on Levels 6 and 7. The chain range belongs to its chain length, is a range only for chains
  long against the separation, and is no distance for a share of the pairs on the registered spheres. The front of first
  receipts has six sides along the gateway directions of the screen, with the closed-form amplitudes 2/35 and 2/143 of
  counting gateways on a lattice of triangles: a property of the wiring that stores the records. A limiting speed on a
  clock: not yet shown. Register row `ow-29-em-waves` (Partial) lists PR-53.

## The experiment

**E29-A, a second transverse response (link 8a; serves rows 20, 31).** Record sought: the rank-two transverse readout
that `transverse_rank_two` and `thm:seam-maxwell-continuum` take as given. Step 1, static and exact: on the Level 1
joined chart (each owner's 30 cell seams and 20 faces joined to its gateways at the mouths, as in
[`physical_layout`](../row_28/layer2_predictions/same_flight/compatibility.py); 2,400 internal and 105 gateway seams;
the face rule that closes gateway faces through internal seams registered before the run) compute for every receiver the
rank, outside the plane of its mouths, of a declared internal-seam reader over the face-circulation space. Step 2, where
a rank is nonzero: source owner 9 releases three independent launches on matched copies, receivers 21 and 13 read their
vector histories, receiver 33 is held out. Comparisons: a 2 × 2 response with nonzero determinant across each receiver's
bearing in its arrival window; the direction of least response turns with the bearing; both receivers agree on the
handedness of a launch pair; their two lines of sight predict the bearing of receiver 33. Controls that can fail: curl
off; internal faces removed, which has to return the gateway-only readings; a planted cubic chart with three directions,
which has to pass. Exact rationals on the complete Level 1 sphere; minutes.

**E29-B, the limiting speed (link 8b).** The race E21-A of [row 21](row_21.md) ran with a released pulse as channel F
and each reflector's own gateway seams as its detector ([signal race](../experiments/signal_race/README.md)): for every
reflector, the two-way time on one hand against the observer's own range to it, for the pulse, the journal and a neutral
stock. One limiting speed is not yet shown. The round reading of the long-wave band belongs to the control sphere with
every gateway enrolled, to a 16-record carrier and to the chain ruler. The journal receipt and the first nonzero field
reading return before it on the declared calendar, and on the registered enrollment no declared face chart gives the
pulse as one function of range. Next record: the two-way time of the pulse on a face chart and a calendar fixed by a
record of the law, at two carrier periods. Link 9: the decision on the phase of the coherent face step, then the delayed
crossing of a face-free seam at two seam values ([seam field on matter](../premises/seam_field_on_matter/README.md)).

## The challenge

The wording names electromagnetic disturbances that travel at the limiting speed. A reading of the row takes them as
waves of a field that fills a given space between its readers. On Reciprocal Seam the seam field is a ledger written
when charge moves and read as signed increments. Its recurrence is Maxwell's on the surface where records are stored,
and on a surface a gauge field has one transverse polarization, as in ordinary electrodynamics with two space
directions. Two polarizations belong to the description with three directions. So does the limiting speed: it is a
property of every channel read on one clock, and no single wave owns it. Maxwell's equations on a supplied domain with
three directions explain the law's records only once those records supply the domain.

## Answer to OpenWave

Row 29 asks for Maxwell dynamics and transverse disturbances at the limiting speed. In an OPH universe a released pulse
is a history of signed seam readings that receivers at surveyed stations compare. Proved: the seam update preserves
the Gauss difference at each owner, so an opening that satisfies Gauss's law retains it. The Maxwell form follows for
the stated face-local, rotation-covariant quadratic action, and the continuum limit has two polarizations on a
supplied three-direction domain under its stated hypotheses. Measured on Reciprocal Seam with a declared field
update: released pulses obey the Maxwell recurrence, three receivers identify all 207 preparations, 3,504 held magnetic
readings are predicted, and the screen wave is transverse with one channel per momentum. Not yet shown: a second
transverse response at one momentum, and one limiting speed on an observer's clock. No record on file identifies a
signal with a limiting speed: a journal delivery is no free wave, directed tags outrun the wave on one booking calendar,
and in a race of three channels on one hand the round reading of the long-wave pulse belongs to a control sphere whose
regular wiring supplies it.
