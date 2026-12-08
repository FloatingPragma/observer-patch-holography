# Row 31 · Orbital quantization (atomic levels)

**Well-posed on observer records.** Official requirement ([OW-31](../../../../evaluation/openwave_criteria.json)):
"Observe standing-wave bound levels with a hydrogen-like spectrum, including characteristic spacings."
[All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`, run manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The criteria file holds no Reciprocal Seam result
for this row, and the law folder holds no row 31 record. Row programme: [row 31](../ROW_PROGRAM.md).

## The observation

A grating spectrometer splits the light of a hydrogen discharge into the Balmer lines at 656.3, 486.1, 434.0 and
410.2 nm. Their inverse wavelengths follow R(1/4 − 1/n²) (Balmer 1885, Rydberg 1888), and the other series follow
1/n₁² − 1/n₂². Franck and Hertz (1914) read the same discreteness as steps in an electron current through a vapour. The
readings are frequencies on one clock, and their ratios are pure numbers: the gaps from the lowest level stand as
3/4 : 8/9 : 15/16.

In an OPH universe a preparer holds a positive unit at a named station and releases a light negative unit near it, in a
preparation that can be repeated. Observer O prepares the pair in a superposition of two bound levels and reads their
beat as a phase rate on its own cell clock, by comparing two read times. The threshold is O's reading on the separated
pair. Receivers placed by O's ruler count the nodes of each level. The row holds for O when the beats of one preparation
on one clock stand in the hydrogen ratios, with (E₂ − E₁)/(E₃ − E₁) = 27/32 predicted before it is read, and when the
levels crowd toward the threshold. Neither light nor an absolute Rydberg enters this comparison.

## The chain

1. **One public history and the quantum rules.** `thm:confluence` ([flagship
   L1021-1027](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1021), journals
   [L1027-1043](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1027); Lean
   [`newman_unique_nf`](../../../../../Lean/ObserverPatchHolography/AbstractRewriting.lean#L97)): each observer holds
   one complete journal under every maximal accepted schedule. `thm:born` ([flagship
   L1151-1171](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1151)): completed records carry
   the weights Tr(ρP) on a declared algebra and state. Between records an isolated system evolves by a unitary generated
   by its Hamiltonian ([register](../../../../../docs/registers/OBSERVABLES.json) row `schroedinger`, Demonstrated; Lean
   [`schroedinger_frame_duality`](../../../../../Lean/EventAlgebra/SchroedingerFrameFlow.lean#L189)). **proved**; the
   algebra and state are **declared**.
2. **One clock for all lines.** Flagship `sec:cell-clock`
   ([L1496-1544](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1496); Lean
   [`Time.ClockComparison`](../../../../../Lean/Time/ClockComparison.lean)): each cell beats at (5 − √5)/2 per booked
   exposure, and the rate calibrated on Level 10 predicts all 32 held click counts of the level-202 region, the ratio of
   the two rates lying between 0.999752 and 1.000186. **measured** ([clock record](../../CLOCKS.md)). Ratios of beats on
   one clock need no unit of time. On one cell an owner reads all six lines of a port-zero load on one hand from 33
   consecutive pulses ([resonance on one cell](../experiments/cell_resonance/README.md)). A commissioned battery gains
   rungs at the same lines by construction and calibrates no energy. On the booked exposures of release
   `20261201-versioned-v3`, which lie on four residues of the twelve-pulse period, a list of several lines needs a
   declared branch, a reader with nonnegative amplitudes and the fewest lines, or exposures on all residues.
3. **A potential from the charge.** Closed cuts read whole enclosed charges, and the time-averaged seam readings define
   a potential that two stations read ([row 20](row_20.md), links 2 and 3; Lean
   [`sourced_maxwell_solvable_iff`](../../../../../Lean/Screen/SeamChargeContinuity.lean#L463); [camera
   record](../row_20/CAMERA_VOLTAGE.md#reading-voltage-from-signed-contacts)). **proved** and **measured**; the electric
   seam rule is **declared** ([specification](../../SPEC.md#electric-seams)).
4. **The potential changes the phase of a second charge (first open link; proved for static pairs on the declared
   construction).** Minimal coupling of a hopping charge
   to the seam field: Lean
   [`monopoleCoupledAction_eq_augmented`](../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean#L360) and
   [`exchange_action_difference`](../../../../../Lean/Geometry/TransportedChargeForceLaw.lean#L493) (a crossing delayed
   by one step changes the action by q·h·E on the crossed seam). **proved** on a declared action. On the law: the
   registered writes return the same matter and collar amplitudes on all 49 sharp input columns for two electric inputs
   ([row 20 record](../row_20/README.md#one-source-and-one-held-receiver)), and no booked source changed a material
   record two or more seams away in 506,475,778 comparisons on Levels 1 to 4 ([flagship
   L2424-2426](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2424)). **measured**. The exact
   test of this premise ([seam field on matter](../premises/seam_field_on_matter/README.md)): under the registered
   material operations and a face step of unit or affine weight, the phase of a mobile charge is the same for every
   sharp incident word, hence at every separation; this is proved for every finite chart and was not run at several
   separations. The registered face step updates sharp numbers, and the specification fixes no phase for a superposed
   field word. With the electric term of a lattice gauge theory as that phase, exp(−i(h/2)E²) per step on the flux
   sectors, the same reader gains per step h times the lattice Coulomb energy difference of the two positions, and
   opposite charges attract (exact, one cell). On the [declared
   construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) the phase of the coherent
   face step follows from two stated premises: the field is quantized with the step's own bracket and one action unit
   κ, which fixes the step's implementer up to a phase in each charge sector (Stone and von Neumann), and its electric
   factor is local, which fixes exp(−i(h/κ)E_s²/2) on every seam between two faces; on a bridge seam it stays free. κ
   is declared (18 where a number is printed). Under it the phase record of one strict pair follows the word of another
   at the Coulomb rate (h/κ)⟨d_G^A, d_G^B⟩, exactly zero until the field's cone joins their seams, χ(n) = 0 for
   n < r + 2 at ring distance r ([pair
   field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field); [row 20](row_20.md),
   link 4), and independent Fock controls agree with the reader law below 8 × 10⁻¹⁵ ([evidence entry
   E09](https://ldc.floatingpragma.ai/evidence.html#E09)). **proved** for static pairs on that construction. The strict pairs are static two-state sources: the
   field dephases each pair and couples two, their word populations stay fixed between birth and reading, and nothing
   scatters. A mobile charge on that construction is not yet run. PR-161 (Open), PR-54 (Partial).
5. **A light charge that moves, with an inertia: open.** `thm:scalar-limit` ([flagship
   L1427-1451](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1427)) gives the Klein–Gordon
   equation on a flat chart with three directions for a programmed scalar instrument, **proved** on a **declared**
   instrument. On the law, the exact test of this premise ([free body](../premises/free_body/README.md)): no native
   operation moves a settled single on the complete Level 1 and Level 2 spheres (Lean
   [`services_keep_single`](../premises/free_body/FreeBodyCensus.lean)). **measured**. The strict pairs of the declared
   construction have no kinetic term. PR-156 (Open), PR-157 (Partial); [row 30](row_30.md), link 8.
6. **Inverse range in three directions: open.** The rulers that observers read from their agreed records have charts
   with two directions, which describe where the records are stored ([clock and
   ruler](../premises/clock_and_ruler/README.md)), and on such a chart the potential of link 3 grows as a logarithm
   ([row 20 record](../row_20/README.md#port-chords-and-the-direct-tangent-chart), **proved**; held shells,
   **measured**). The inverse-range law needs a range with a radial profile: `prop:effective-lorentzian` ([flagship
   L1567-1575](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1567)) with a **declared**
   radial interval, and Lean
   [`RadialFluxData.inverse_square`](../../../../../Lean/Geometry/InverseSquareShellLaw.lean#L128) on shells whose area
   grows as range squared. PR-87 (Open), PR-29 (Partial); [row 20](row_20.md), link 7. The field of the declared
   construction is a free wave sector in two spatial directions on the complete small spheres, where the comparison
   with a flat continuum gives the static potential of one charge as a logarithm; a potential read on a range of light
   is the remaining experiment ([row 20](row_20.md), links 5 and 6). A field in three directions needs an additional
   localization map ([evidence entry E16](https://ldc.floatingpragma.ai/evidence.html#E16)).
7. **The ladder.** A charge with inertia in an inverse-range potential in three directions has the levels −Ry/n² and the
   gap ratios 27/32 and 5/4. **standard** (Schrödinger 1926; Landau and Lifshitz, Quantum Mechanics, section 36). The
   same reader tells the alternatives apart: an inverse-range potential in two directions gives 25/27, and the
   logarithmic potential of a surface gives 0.687 with no threshold (s-wave continuum values of the radial Schrödinger
   equation).
8. **The bound level on record.** On added exchange circuits two units on adjacent ports at relative phase π lie one
   exchange unit below two free units, measured gap 0.986 (0.857 to 1.180); capture succeeds at distance two in all
   147,456 trials and at distance three in none (flagship `sec:bound-pairs`,
   [L2012-2029](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2012)). **measured**: one
   level, by contact, on added apparatus.

## The premises

- PR-161 (Open), PR-54 (Partial), a seam value that changes a matter record: the test of link 4 stops one mechanism
  under word phases affine in the word, on one cell and on the smallest enrolled closed route of the complete Level 1
  sphere, with a reader that resolves a planted loop phase of 2⁻²⁰ of a turn. The specification states the face step on
  sharp values, and the research record calls the unit weight commissioned. The gauge paper states the input: "No
  operation of the law gives the code a phase from either link quantity"
  ([L1267-1270](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1267)).
  On the declared construction the quantization with κ and the locality premise of the electric factor fix that
  phase, and static strict pairs read each other's field (link 4).
- PR-156 (Open), PR-157 (Partial), a free light charge with an inertia: the free-body test stops one mechanism,
  translation of a settled single by native operations, on Levels 1 and 2.
- PR-87 (Open), PR-29 (Partial), a range with a radial profile: not yet shown. The exact test of this premise ([field
  directions](../premises/field_directions/README.md)): on gateway-only charts the three gateway readings of every owner
  sum to its charge reading, which decides nothing about a radial reading. The field of the declared construction is a
  free wave sector in two spatial directions (link 6).
- PR-160 (Partial), one clock: the cell clock compares frequencies; ratios need no duration per journal version. PR-15
  (Open): an absolute line in hertz or electronvolts needs the clock and energy calibration.
- PR-37, PR-38, PR-39 (Open), the absolute Rydberg: the row's wording does not ask for it.
- Register row `ow-31-orbital-quantization` (Partial on other candidates) lists no premises. The [row
  programme](../ROW_PROGRAM.md) asks for "multiple held transition lines from one shared clock and coupling".

## The experiment

**E31-A, a seam value against the phase of a charge (link 4; serves rows 05, 08, 20, 21).** Record sought: the action
difference q·h·E of `exchange_action_difference`, read as a phase. The exact test of link 4 ran this on one cell and on
the smallest enrolled closed route of the complete Level 1 sphere. Source S sets a seam or the enclosed face to three
values; preparer P holds one −e single in two alternatives, a crossing made at once or one field step later, or a trip
around the face against a parked copy; reader R recombines them and records the in-phase and quadrature bright
fractions. With the face step at unit weight the recombined readings of the joint reader are 1 and 1/2 at all three
settings, and a planted loop phase of 2⁻²⁰ of a turn moves the quadrature. The declared construction supplies the
decision on the phase of the coherent face step, with coefficient 1/κ on every seam between two faces (link 4). On it
the delayed crossing at two seam values on Level 1 seam 0-3, which lies between faces 0 and 1 of the declared face
chart, reads the declared 1/κ: it checks the construction on a carried charge and fixes no independent coupling. Exact
amplitudes; seconds. Not yet run.

**E31-B, the ratio test (links 5 to 7).** Record sought: the spectrum that link 7 predicts, on the construction that
supplies links 4 to 6. Preparation: a complete Level 1 or Level 2 sphere in the collider with a static positive unit,
three colour thirds as in the row 20 reference, and one mobile −e stock. O holds the port-zero hand and reads the beats
of the lowest four levels by Ramsey comparison and the threshold on the separated pair; receivers placed by O's ruler
count nodes. Comparison: (E₂ − E₁)/(E₃ − E₁) and (E₄ − E₁)/(E₂ − E₁) against 27/32 and 5/4, written down before the
reading, with one transition held out. Controls that can fail: with a planted inverse-range coupling in three directions
the reader has to return 27/32; on the surface potential it has to return 0.687 and no threshold; with the source
removed it has to return no level. The bound states have to span many seams. On the declared construction the field
propagates in two directions, where the flat continuum comparison gives a logarithmic static potential (link 6), so the
reader is predicted to return the surface value 0.687 with no threshold against the hydrogen value 27/32. The
prediction stands until the run, which first needs a charge that the law moves and its inertia (link 5).

## The challenge

The wording names standing-wave bound levels. A reading of the row takes them as a wave held by a well in a given space.
Ordinary quantum theory replaced that picture long ago: what is read is a set of transition frequencies, and the orbit
is no reading. OPH keeps this: the levels are beat frequencies on one observer's clock, and their ratios need no unit
and no fitted constant. The hydrogen ratios test two properties of the observers' effective description at once: that
the potential falls as the inverse of the range, and that space has three directions. A surface would show the ratios of
a logarithm, and the light of the declared construction propagates on a surface.

## Answer to OpenWave

Row 31 asks for standing-wave bound levels with hydrogen-like spacings. In an OPH universe an observer reads the levels
of a bound pair as beat frequencies on its own clock, and their ratios, 27/32 for the first three levels, need neither a
unit nor light. Proved or measured on Reciprocal Seam: closed cuts read whole charges and define a potential between two
stations; the cell clock carries one frequency calibration from Level 10 to Level 202 within two parts in ten thousand;
one bound level exists by contact on added circuits. With a face step of unit or affine weight the seam value written
by one charge leaves the phase of another the same at every separation. On the declared construction, which quantizes
the field with the step's own bracket and one action unit κ, the word of one strict pair changes the phase record of
another at the Coulomb rate, and light propagates on a closed surface with two directions, where the flat continuum
comparison gives one charge a logarithmic static potential. Not yet shown: a light charge that the law itself moves,
and a range with three directions on which the potential falls as its inverse. With these the hydrogen ladder is the
textbook spectrum of the effective description; on the surface on which the declared light propagates, the ratio test
is predicted to return the logarithmic value 0.687 with no threshold.
