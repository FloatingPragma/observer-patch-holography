# Row 03 · de Broglie clock (Zitterbewegung)

**[Can two holders recognize the transfer on their own?](../row_04/confined_birth/single/README.md)** Two holders compare three successive electric readings on their shared contact. In all 1,230 simulated windows they recover whether charge crossed at the opening, even without knowing how long they waited. Of the 12 archived zeros, three later oscillate because of nearby transfers. The first five readings predict 660 later values. The same rhythm occurs with and without a transfer. A supplied quantum detector can identify the charge with worst predicted error below 0.51%. The rhythm alone cannot identify a particle clock.

**Well-posed on observer records.** Official requirement ([OW-03](../../../../evaluation/openwave_criteria.json)):
"Measure an internally initiated, frequency-rigid oscillation whose angular frequency equals the measured rest energy
divided by ℏ." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)). Row record: [row 03](../row_03/README.md). Clock record:
[what times an observer's history](../../CLOCKS.md).

## The observation

Physicists read matter-wave phases in interferometers: electron diffraction and atom interferometers record fringes
that follow the phase p·x − Et/ℏ. Extended to a body at rest, that phase turns at E0/ℏ, and de Broglie read it as a
clock the body carries. Dirac's equation adds Zitterbewegung: Schrödinger (1930) found that the position of a free
electron trembles at 2mc²/ℏ, from the interference of its positive- and negative-frequency parts. No laboratory
record resolves that tremble on a free electron; trapped-ion simulations of the Dirac equation (Gerritsma and
co-workers, 2010) record it on a prepared superposition. Every one of these readings is a fringe or a beat on the
experimenter's clock.

In OPH no particle carries a clock. A particle exists only in the effective field descriptions that observers fit to
their records once the sphere has settled, and every clock is some observer's own record. What observers can record is
a beat along their own clocks, and the chain below proves that they do. On Reciprocal Seam:

- **Preparer and reader.** The owner of a twelve-port cell prepares one load in a fresh cosine or sine preparation of
  the cell's two port-zero modes (the uniform mode and the slow mode bright at port zero), exposes it by its own booked
  pulses, which advance its hand, and reads its port-zero detector.
- **Clock.** The owner's own hand: booked exposure, in native units. No journal version carries a sample of it.
- **Compared records.** Click fractions at 33 exposures in cosine and sine cohorts, across 3,785,140 observers per
  arm on Level 10; the Level 10 rate against 32 held-out click counts in the Level 202 region; seven labelled turns
  that a beacon sends to the central observer of the region, read on that observer's own hand.
- **What they record.** A beat at Δ = (5 − √5)/2 = 1.381966 per unit of booked exposure, the same on every sphere and
  unchanged when a pair forms. The clock receipts come from release `20261201-versioned-v3`
  ([frequency transfer](../../clocks/frequency-transfer.json), Level 10 input SHA-256
  `9afd63da559717c11ff665c328df355411e406973d1e073024ebefff00899999`).

## The chain

1. **proved.** Consensus normal form, `thm:confluence`
   ([flagship line 977](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1022)): the click
   records are shared records.
2. **proved.** Observer clocks. [`ClockComparison.lean`](../../../../../Lean/Time/ClockComparison.lean#L106):
   `calibration_unique` (two shared events fix the positive affine comparison of two clocks) and
   `affineConsistent_iff_crossMultiplication` (a third event tests it).
   [`PhysicalCalibrationImport.lean`](../../../../../Lean/Thermodynamics/PhysicalCalibrationImport.lean#L543)
   `tick_declaration_not_forced`: journal versions fix no duration. **declared:** the clock exposures of booked swaps
   and pulses (`sec:supplied`, [flagship line 3014](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3205)).
   **declared** for the strict-pair experiment below: each owner counts one tick per committed record from its home
   record ([clock record](../../CLOCKS.md)), and one field step runs per comparison round, with joint readings at equal
   record counts. A sealed catalogue supplies no further ticks; a longer trace needs a continuing record program with a
   finite record horizon, one time-homogeneous completely positive transition on code, program memory and record
   register whose active steps each write one outcome and apply, as their phase part, the reference modular
   automorphism at θ/log 3 for a phase step θ.
3. **proved, exact.** Cell levels, `thm:rank-three`
   ([flagship lines 1262 to 1281](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1361)): the
   twelve-port adjacency has eigenvalues 5, √5, −1, −√5 with multiplicities 1, 3, 5, 3, so the cell generator
   (5I − A)/2 has levels 0, Δ, 3 and (5 + √5)/2, and the three-direction band sits at Δ (join "Three-dimensional
   carrier completion", [line 2943](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3146):
   "the clock reads that band").
4. **proved, exact.** The click law, `sec:cell-clock`
   ([flagship lines 1406 to 1412](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1496)):
   fresh cosine and sine preparations give port-zero arrival probabilities 1/6 + cos(Δt)/(4√3) and
   1/6 + sin(Δt)/(4√3) at exposure t. It follows from link 3: port zero carries weight 1/12 in the uniform mode and
   1/4 in the slow mode aligned with it, so an equal superposition gives (1/12 + 1/4)/2 = 1/6 plus a beat of amplitude
   (1/12 · 1/4)^½ = 1/(4√3).
5. **measured.** The observers' fits contain Δ: Level 10, 1.381997 (1.381823 to 1.382175) outbound and 1.381940
   (1.381837 to 1.382028) on the corrected round trip, simultaneous 99%; Level 13, 1.381955 to 1.381978 at 95%;
   2,273,398 bookings in the Level 202 region, 1.382059 (1.381818 to 1.382284)
   ([flagship lines 1413 to 1420](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1503);
   [clock results](../../clocks/results.json)).
6. **measured.** Frequency rigidity, with a held-out transfer. From 3,528,248 Level 10 bookings, 0.1151656 revolutions
   per booked π/6 pulse (99%: 0.1151510 to 0.1151808) predicts all 32 held-out click counts of 2,438,364 bookings in
   the Level 202 region, outbound and on return; a rate 0.1% slower leaves 13 outside, 0.1% faster leaves 9; the rate
   ratio lies in 0.999752 to 1.000186. The Level 202 rate predicts all eight click fractions of 12,831 formed-pair
   bookings on Level 13. A beacon's turns read on the central hand at period ratio 0.999975 (0.999103 to 1.000848);
   doubling only the central exposure gives 0.499981
   ([flagship lines 1422 to 1435](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1512)).
   Nothing drives the beat during the exposure except the reader's own hand. The fresh preparation and the booked
   exposure are declared (link 2).
7. **proved,** on the declared Lorentz module.
   [`InternalClockRestFrequency.lean`](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L81):
   `hasDerivAt_restPhase` (the rest phase turns at the declared mass) and `internalClock_period_rigidity` (its periods
   are exactly 2πn/mass), with
   [`NativeMassIdentifiability.lean`](../row_02/native_mass_identifiability/NativeMassIdentifiability.lean#L11)
   `outcome_phase_invisible` (a common phase changes no outcome). Gives: the de Broglie rest phase belongs to the
   effective plane-wave description, and what an observer records of it is a beat between two alternatives.
8. **proved,** on the programmed scalar instrument. `thm:scalar-limit`
   ([flagship lines 1349 to 1373](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1427)): on
   the cyclic plane of the equal coin the walk rotates through E(θ) and e*Uⁿe = cos(nE). The probability that the
   detector finds the prepared code again is cos²(nE) = ½ + ½cos(2nE). At zero momentum E = hω0 + O((hω0)³), with the
   rest frequency ω0 = π|s|/L ([line 1388](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1480)).
   Read on the instrument's fair material clock, every event probability at t = 2rh lies within
   tε/h + B²th + Pr(N_r > C) of the Klein–Gordon value. Gives: the detection probability trembles at 2ω0, twice the
   rest frequency, on the instrument's own clock. **declared:** routing, order of contacts, private register and clock
   cadence ([lines 1399 to 1401](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1489)).
9. **standard.** A Klein–Gordon or Dirac field at rest evolves as cos(ω0t) = (e^{iω0t} + e^{−iω0t})/2, and every
   probability read on it beats at 2ω0 = 2mc²/ℏ. The beat is the difference of two branch energies, unchanged by a
   common energy shift (Schrödinger 1930; Bjorken and Drell, Relativistic Quantum Mechanics, chapter 3).
10. **open (first open link).** An independent energy reading of the same gap: a work meter that prices the gap whose
    beat the clock records, with one ℏ for every line. The chamber's spectral analyzer reads lines at 40, 41.381966,
    43 and 43.618034 with weights 1/12, 1/4, 5/12, 1/4, spaced by the cell levels
    ([energy exchange, lines 346 to 349](../row_02/energy_exchange/README.md)); it projects on the eigenbasis of the
    same declared generator ([`project_spectrum`](../row_02/energy_exchange/vacancy_spectrum.py#L87)), so it is not
    independent. The resonance on one cell ran on a commissioned battery
    ([record](../experiments/cell_resonance/README.md)). The owner and the battery observer read the same six lines,
    with one ratio 0.99993 between the battery's rung spacing and the owner's click rate. The construction supplies this
    agreement: the rung of the battery is a rate on the owner's booked exposure, and a battery that runs 3 percent fast
    moves the ratio to 0.971 and passes on the five held-out lines all the same. The battery is a second clock at the
    same lines and prices no energy. As an independent calibration the weight step of `sec:mass` is stopped on the
    registered work probe: its two energy models are constant on the one-load words of the cell, and a nonzero price is
    the declared bias. The record that would make the calibration independent is the populations of the four port-zero
    frames in a reference that a registered process of the law leaves, with (log population ratio) / (click line) one
    positive constant on three independent gaps. On the [declared
    construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) another gap meets the
    relation of this link: a strict pair in the quantized field, whose owner reads a beat at the pair's field energy over
    one action unit `κ` per record, the same `κ` for every pair, with no exposure booked (experiment below). It prices
    the pair's gap, not the cell's, and `κ` is declared.
11. **not yet shown.** The programmed scalar's chart and limit from the law's own records
    ([flagship line 2913](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3107)), so that the
    beat of links 4 to 6 and the tremble of link 8 belong to one excitation in one effective description.
12. **not yet shown.** The gap identified with the rest energy of the excitation that [row 02](row_02.md) weighs
    (PR-156), and seconds: one booked pulse of one Planck time would turn the hand 2.1362 × 10⁴² times per second
    ([flagship line 1452](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1542)).

## The premises

- **Observer clocks** (links 2, 5, 6): PR-175 (Partial) and PR-176 (Partial) in the
  [register](../../../../../docs/registers/OBSERVABLES.json). The cell-clock fits, the held-out transfer and the
  beacon comparison measure them on Levels 10, 13 and 202 of release `20261201-versioned-v3`. The Level 10 manifest of
  release `20261203-electric-seams-v1` (SHA-256 `e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b`)
  does not carry the clock input digest; a reread on that release binds the clock to it.
- **Booked exposures and fresh preparations** (link 2): declared by the construction.
- **PR-157** (Partial): the plane-wave phase, with phase rate equal to energy. The resonance below discharges no part of
  that identification for the cell's gaps: the rung of the battery is a rate on the owner's own booked exposure, so the
  records of the owner and of the battery observer do not tell an energy reading of the gaps from a second clock at the
  same lines. On the declared construction a strict pair's phase rate equals its field energy over `κ` (below), which
  supplies the identification on the gap of a strict pair, on that construction, and leaves the cell's gaps open.
- **PR-156** (Open) and **PR-15** (Open): rest energy of a named excitation, and laboratory units (link 12).
- **Programmed scalar** (link 8): proved on declared apparatus; from the law's own records not yet shown (link 11).
- **Reunion of two alternatives of unequal proper duration**, another OPH reading of the row: it needs a translation
  branch, which no native operation supplies on the complete Level 1 and Level 2 spheres, and every tested reunion has
  equal route clocks ([the exact test of the free-body premise](../premises/free_body/README.md)). The load difference
  that travels before settlement was read at reunion on the complete Level 1 sphere: for a launched code stock with a
  held reference the end owner reads at most 1/25, the value of an independent stock, and the launch owner reads 1, so
  the law's own primary pass is stopped as that branch on this construction
  ([one body or a relay](../experiments/one_body_or_relay/README.md)). The beat along the observer's own clock does
  not need that route.
- The register row `ow-03-de-broglie-clock` (Partial) lists PR-157 only.

## The experiment

**Resonance on one cell (premise: the energy-rate identification of PR-157 for the cell's gaps).** The test ran on a
commissioned battery ([record](../experiments/cell_resonance/README.md)). Preparation: one load placed at port zero of
one twelve-port cell under the registered one-cell generator; separately the fresh cosine and sine preparations of the
clock. Observers: the cell owner O reads port-zero clicks at 33 consecutive pulses of its own hand with no battery and
fits every line; the battery observer B holds a commissioned three-rung battery of rung spacing g on rung 0, coupled to
the cell by a booked port-zero contact of fixed strength and exposure, and reads the rungs gained for g from 0.40 to
4.00 in steps of 0.01; a weight observer W prices B's rung by the weight step of `sec:mass`, by the registered seam
survey and by the populations of the port-zero frames. Readings: O and B both read the six level differences 0.618, Δ,
1.618, √5, 3 and (5 + √5)/2. The ratio (battery line) / (click line), fixed on the line at 3, is 0.99993, and each of
the five held-out battery lines lies within 0.0041 of the ratio times the click line on the scan grid, against a
criterion of 0.01. With ports 1 and 2 disconnected both read nine lines, matched one to one by the same ratio, and three
of the six lines persist on that pair. Three hand programs separate O's clock record by 0.1016 and move B's centres by
at most 0.0011. A common energy per unit of load moves no line. A battery detuned by 0.20 or more from every line gains
a rung with probability at most 0.00048, against 0.012 on the weakest line.

Outcome: the records do not tell an energy reading of the gaps from a second clock at the same lines. The agreement is
supplied by construction: B's rung is a rate on O's own booked exposure, so O and B read the level differences of one
generator twice. A battery that runs 3 percent fast moves the ratio to 0.971 and passes on the five held-out lines all
the same, and a planted battery whose rung label is not linear in its rate misses by 0.042. One mechanism is stopped: as
an independent calibration of the rung, the weight step of `sec:mass` is stopped on the registered work probe, whose two
energy models are constant on the one-load words of the cell, so that a nonzero price is the declared bias and a planted
nonlinear price table passes the checks of the instrument. The seam survey reads the terms of the same generator with
their declared weights. The collider's work meter prices its own rung through supplied energies and a declared field
budget, and no registered operation couples it to the cell or to the battery.

**Populations of the port-zero frames (link 10).** Record sought: a count that prices the gap with no exposure booked. W
counts the populations of the four port-zero frames of the cell, and of B's rungs, in a reference that a registered
process of the law leaves. Comparison: (log population ratio) / (click line) is one positive constant on three
independent gaps, hence on all six lines (Lean
[`slope_eq_beta`](../../../../../Lean/Thermodynamics/GibbsReferenceEnergyIdentification.lean#L296), with the Gibbs form
and β as declared clauses). Controls that can fail: on a planted Gibbs reference at β = 1/2 the reader returns 1/2 on
six lines, and on the port-zero load after an unread exposure it returns −0.795 to +0.827. The native preparations
examined read no positive β, and the registered native two-station load records fit no contrast temperature
([record](../row_02/NATIVE_ENTROPY_REFERENCE.md)), so a positive β on the port-zero frames is not yet shown. The
reference needs a process with feedback on the modes of the hand, such as a repair or the memory refresh of the flagship
([lines 1212 to 1216](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1299)). The other route
is a recoil on a mass shell ([row 02](row_02.md)). The same record serves row 02, as the work standard that a
vacuum-referenced weighing needs.

**Strict pairs in the quantized field (the relation of link 10 on the gap of a strict pair).** Preparation: the
registered settlement of the complete Level 1, 3 and 4 spheres on the [declared
construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres). A strict birth displaces the
field on its seam by one charge unit, and the pair is held with no exchange booked between birth and reading.
Observers: the owner of each pair reads its phase and quadrature readers at its own record counts `v`. Comparison: the
beat that the owner reads against the energy that the step's conserved form gives the pair's static field. With the
declared quantization (action unit `κ`), the locality assumption of its electric factor and one field step per record,
the reader law gives `(1 + V cos Θ(v))/2` in phase and `(1 + V sin Θ(v))/2` in quadrature, with `V = e^{−Γ}` and
`Θ(v) = v θ_G + (1/κ) Σ_j g_j sin(v φ_j)`. The phase advances per record by `θ_G = (h/2κ)‖d_G‖²`, the pair's Coulomb
energy over `κ` per field step, with `‖d_G‖² = 9 R_eff` for the resistance `R_eff` across the pair's seam and
`κΘ(1) = 3/2` for every pair. One `κ` serves every gap. The radiative remainder obeys `|Θ(v) − v θ_G| ≤ Σ_j g_j/κ`,
and `e^{−2 Σ_j g_j/κ} ≤ V ≤ 1`, so the beat is rigid on the owner's clock up to that bound. Independent two-mode Fock
controls agree with these formulas below 8 × 10⁻¹⁵ at 48 levels per mode
([E09](https://ldc.floatingpragma.ai/evidence.html#E09)). The observer protocol ran on every strict pair of the
registered seed and sixteen further seeds at each level, 51 preparations and 4,683 pairs: every pair reads phase 1 at
birth, link 1/2 and a third read of 3/4, by exact rational branch enumeration
([E17](https://ldc.floatingpragma.ai/evidence.html#E17)). Controls that can fail: a parked pair reads 1 in phase and
1/2 in quadrature at every record. The phase reading depends on the declared schedule, since one field step per
received origin assigns other step counts to the same records. On a bridge seam `V = 1`; the step leaves the seam
factor there free, and the locality assumption `a = 0` gives `θ_G = 9h/(2κ)`.

Outcome: the relation of link 10 holds on the gap of a strict pair, on the declared construction, and link 10 stays
open for the cell's gap. On that construction a strict pair gives its owner a frequency-rigid beat,
started by its birth, whose rate per record is the pair's field energy over one action unit, the same for every gap,
with no exposure booked. The relation follows from the declared quantization and the locality premise of its electric
factor, and `κ` is declared; its value in laboratory units is PR-15. The schedule of one field step per record and the
clock of one tick per record are declared. The strict pair is a static two-state source and no released excitation,
since the free body is stopped ([free body](../premises/free_body/README.md)), and its Coulomb energy is not identified
with a rest energy (PR-156). The cell's gaps stay unpriced.

## The challenge

A reading of the row takes the oscillation as a clock that a particle carries. The solution does not adopt that
reading. In OPH a particle exists only in the effective field descriptions that observers fit once the sphere has
settled, and a clock is always some observer's own record. Ordinary quantum theory says the same about the readings:
the rest phase e^{−iE0t/ℏ} of a stationary state is a global phase that no detector registers, every recorded
oscillation is a beat between two levels or two paths, and Zitterbewegung appears only in a prepared superposition of
positive- and negative-frequency parts, at their difference frequency. In place of a carried clock the solution takes
what observers read along their own clocks: a beat at an energy gap divided by ℏ, which in the effective field
description is the tremble at twice the rest frequency. What is proved and measured is the beat that an observer reads
along its own clock (links 4 to 6). The energy reading of its gap, the tremble from the law's own records and the
identification of the gap with a rest energy are links 10 to 12.

## Answer to OpenWave

The row asks for a self-starting, frequency-rigid oscillation at the rest energy divided by ℏ. In the Reciprocal Seam
universe no excitation carries a clock; each observer reads, on its own hand, a beat at (5 − √5)/2 per unit of booked
exposure between the two port-zero modes of its cell. The fresh preparation and the booked exposure are declared.
Proved: the click law 1/6 + cos(Δt)/(4√3) from the cell's exact levels, and, on the programmed scalar instrument, a
return amplitude cos(nE) whose detection probability trembles at twice the rest frequency of the Klein–Gordon
description on the instrument's own clock. Measured, on release `20261201-versioned-v3`: the beat on Levels 10, 13 and
202, with the Level 10 rate predicting all 32 held-out Level 202 counts to a rate ratio between 0.999752 and 1.000186.
On one cell a commissioned battery gains rungs at the six lines that the owner reads on its own hand. The construction
supplies that agreement, since the rung of the battery is a rate on the owner's booked exposure, and it prices no
energy. On the declared construction of the quantized field each strict pair gives its owner a second beat, rigid
up to a bounded radiative remainder, whose rate per record is the pair's field energy over one action unit `κ`, the
same `κ` for every pair, with no exposure booked; the quantization, `κ`, the schedule and the clock are declared
there, and the pair is static. Not yet shown: an independent energy reading of the cell's gap, whose deciding record is the populations of the
port-zero frames in a reference that the law's own process leaves; the same tremble from the law's own records; a
released excitation; and a gap identified with the rest energy that row 02 weighs.
