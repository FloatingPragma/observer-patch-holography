# Row 30 · Quantum wave equation (Klein–Gordon)

**Well-posed on observer records.** Official requirement ([OW-30](../../../../evaluation/openwave_criteria.json)):
"Recover the Klein–Gordon energy–momentum relation for propagating matter using independently identifiable spatial and
temporal observables." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`; Level 202 radius-7,904
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, Level 1 manifest
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Row record: [row 30](../row_30/README.md).
Simulator: [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider).

## The observation

Davisson and Germer (1927) read the angle at which electrons leave a nickel crystal: a wavelength h/p against a lattice
spacing known from X-rays. Bertozzi (1964) timed electrons over a surveyed flight tube and read their energy in a
calorimeter: the speed saturates while the energy grows, E² = p²c² + m²c⁴. Together: a frequency read on a clock and a
wavenumber read on a ruler, taken by separate instruments, obey ω² = c²k² + ω₀² with one ω₀ for each kind of matter.

In an OPH universe a preparer releases an excitation. Observer O reads its frequency ω as a phase rate on its own cell
clock, against a parked reference of the same kind. Receivers at stations that O has placed with its own ruler, by range
and bearing, read the spatial phase, which gives k. O fits ω² = c²k² + ω₀² at two momenta and predicts a third held out.
Two further comparisons make this the row's relation: the slope c equals a limiting speed read independently, which
light supplies on the declared field construction of the complete small spheres (link 3) and which the race of [row
21](row_21.md) is to supply on the law's own signal ([signal race](../experiments/signal_race/README.md)), and ω₀
stays the same when O turns the bearing of the launch.

## The chain

1. **One public history and an agreed order.** `thm:confluence` ([flagship
   L976-982](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L976), journals
   [L1017-1033](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1017)),
   `thm:source-causal-precursor` ([flagship
   L1539-1566](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1539)); Lean
   [`newman_unique_nf`](../../../../../Lean/ObserverPatchHolography/AbstractRewriting.lean#L97),
   [`Geometry.SourceDerivedSpacetimeCarrier`](../../../../../Lean/Geometry/SourceDerivedSpacetimeCarrier.lean). Each
   observer holds one complete journal under every maximal accepted schedule, and the journals form a finite causal set
   whose heights are no clock. **proved**; **measured**: eight dispatch orders, one set of journals ([flagship
   L1035-1037](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1035)).
2. **A clock.** Flagship `sec:cell-clock`
   ([L1405-1453](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1406)): each cell beats at
   (5 − √5)/2 per booked exposure. `thm:two-frequency-records` ([spacetime paper
   L953-966](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L953);
   Lean [`common_random_time`](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63)):
   two fringes with irrational frequency ratio fix one elapsed time. **proved**; **measured** on Levels 10, 13 and 202.
   The law fixes no duration per journal version (Lean
   [`Time.ClockComparison`](../../../../../Lean/Time/ClockComparison.lean)). On one cell an owner reads all six lines of
   a port-zero load on one hand from 33 consecutive pulses, and nine on a cell with two ports disconnected
   ([resonance on one cell](../experiments/cell_resonance/README.md)). On the booked exposures of release
   `20261201-versioned-v3`, which lie on four residues of the twelve-pulse period, a list of several lines needs a
   declared branch, a reader with nonnegative amplitudes and the fewest lines, or exposures on all residues.
3. **Rulers.** The exact test of this premise ([clock and ruler](../premises/clock_and_ruler/README.md)) reads
   first-receipt ranges and chain ranges from the agreed order on complete spheres of Levels 6 to 8. With every gateway
   enrolled the chain ruler fits a flat chart with two directions to 0.10 to 0.21 percent. On the registered spheres
   both rulers miss a flat chart by 2 to 6 percent on average, the mean misfit alone does not tell a corner of the
   screen from a large face on Levels 6 and 7, and the chain range is no distance for a share of the pairs.
   **measured**. An observer with its own row holds two ranges to each station and no bearing. The chain range belongs
   to its chain length and is a range only for chains long against the separation. The front of first receipts has six
   sides along the gateway directions, a property of the wiring that stores the records; the test identifies no signal
   and reads no limiting speed. The two directions of the charts describe where the records are stored, and neither
   ruler has a unit of time. Light of the
   [declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) supplies a clock,
   a ruler and a limiting speed on the complete small spheres
   ([sphere light](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_light)). Under
   the declared schedule of one field step per tick of every station, the arrival notes of observer 0's pulse follow
   one speed, t = t0 + k(R/c)θ with k from 0.990 to 0.995 on Levels 4 to 7, and observer 0 reads ranges from arrival
   steps and bearings from three seam records, with held-out median errors of 1.4 % and 2.8° on the regular screen and
   7.9 % and 10.3° on the registered seed at Level 4. These light records measure two directions of space on a closed
   sphere: the angle excess of light triangles follows the enclosed area over R², and the lines of observer 0's own
   record give R/c = 25.91 ticks at Level 4. **measured** on a **declared** construction.
4. **Three directions.** `thm:rank-three` ([flagship
   L1262-1274](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1262); Lean
   [`portGram_eq_four_p3`](../../../../../Lean/Screen/PortGramRepairBand.lean#L54)): one cell's slow response has three
   independent directions. **proved**; "the federation needs its own observation map" ([flagship
   L1295-1296](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1295)). On a programmed scalar
   instrument on the same carrier, observers recover three directions from anonymous detector counts: largest
   discrepancy 0.001022 within a tolerance of 0.01, and a chart with two directions errs by at least 0.11377 (flagship
   `sec:blind-chart`, [L1300-1334](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1301)).
   **measured**; the routing is **declared**.
5. **The wave equation on the programmed instrument.** `thm:scalar-limit` ([flagship
   L1349-1373](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1349);
   [proof](../../../../experiments/seam_program/PROOF.md), which compiles the instrument from seam events of the
   contrast-memory candidate; no Lean module). The walk U = S(2ee* − I) with three spatial indices and one periodic
   private index converges at fixed momentum to the propagator of (∂t² − ¼Δ + π²s²/L²)φ = 0 on a flat chart with three
   directions: wave speed 1/2, rest frequencies π|s|/L. Error per period at most (hB)³/4 on the band ω ≤ B; read with a
   fair material clock, tε/h + B²th + Pr(N > C). **proved** on a **declared** instrument: "The routing, the order of
   contacts, the compact private register and the clock cadence are apparatus of this instrument" ([flagship
   L1399-1401](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1399)).
6. **A smooth description.** `prop:effective-lorentzian` ([flagship
   L1477-1485](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1477); spacetime paper
   `prop:smooth-effective-descriptions`,
   [L2732](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2732);
   no Lean module): for every finite menu of readouts of a free scalar field on a declared radial interval over the
   screen, a smooth static metric with one time and three space directions predicts them within any ε. **proved**; "the
   readouts of the law are instruments on finite registers" ([flagship
   L2994-2998](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2994)). The mass shell
   E² − c²|p|² is one invariant for observers in relative motion (flagship `sec:mass`,
   [L1898-1907](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1898); Lean
   [`fourMomentum_time_sq_eq_mass_sq_add_spatial`](../../../../../Lean/Geometry/MassShellKinematics.lean#L70)),
   **proved** on a declared Lorentz module.
7. **On the law's bonds, a declared array.** One neutral stock on a periodic array of twelve-port cells with all 30
   internal bonds and three mouths open has seven conical doublets and ten flat bands; on the lowest pair
   ω² = s²k² + 3s²η²/4 in the limit, s ≈ 0.0028113373, with a uniform error bound ([spectrum
   record](../row_30/CELL_SPECTRUM.md#a-bound-for-the-massive-longitudinal-reading)). Four held settings fall inside
   their forecasts on a dimer clock, and packets move −8.978 and +8.984 columns against +0.001 under ordinary service
   ([readings record](../row_30/CELL_READINGS.md#calibrations-and-held-frequencies)). **measured**; the periodic wiring
   and the continuous exposure are **declared**. The exact test of this premise ([choice
   ledgers](../premises/choice_ledgers/README.md)): every allowed transverse winding η gives ω² = c²k² + ω₀² to leading
   order in the inverse period, held-out misses at most 1.91 × 10⁻⁴; ω₀ = (√3/2)·s·a·|η| follows the winding that the
   preparation chose and vanishes at η = 0; the same frequencies fit a massless wave in two directions; the packet ran
   at η = 0 and the massive frequencies were read at η = ±2. Light ranges the two directions of the screen on the
   complete small spheres (link 3). This array is a declared periodic copy of the screen's tangent on which no light
   is ranged, so no light record says whether the stock's transverse winding is motion along a light-ranged direction
   or an internal register; E30-A decides whether the winding reads as a rest term.
8. **The same relation from the law's own records: open (first open link).** Flagship `tab:acceptance`, row "Programmed
   scalar": "The same chart and limit from the law's own records"
   ([L2911-2914](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2911)); row "Mass": "A free
   recoil or a vacuum-referenced dispersion on one native excitation"
   ([L2901-2904](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2901)). Three records are
   asked for. (a) An excitation that the law itself moves. The exact test of this premise ([free
   body](../premises/free_body/README.md)): no native operation moves a settled single on the complete Level 1 and Level
   2 spheres (164 contacts and 22 abstentions; 671 and 118; Lean
   [`services_keep_single`](../premises/free_body/FreeBodyCensus.lean)); every translation on record is booked or
   declared. Among the 136 signed launches of the complete Level 1 sphere, whose load difference travels before
   settlement, the reunion detector accepts a launched code stock with probability 1 at its launch owner and with at
   most 1/25, the value of an independent stock, at every other owner
   ([one body or a relay](../experiments/one_body_or_relay/README.md)); on the primary pass the one transfer of load is
   the single step of a strict birth. The quantized field of the declared construction
   ([pair field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)) leaves each
   strict pair where it is born, a static two-state source: its phase reader gives one frequency at k = 0, a phase of
   hE/κ per field step with E the Coulomb energy of its link, which is one point and no dispersion.
   (b) O's clock and ruler on the same events: the central journal read as a field fails the uniform
   nearest-neighbour wave equation, and a first detection reads no gap (`prop:first-arrival-gap`, [spacetime paper
   L1079-1097](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1079)).
   Light of the declared construction gives a clock and a ruler on the same stations (link 3); the events of a mover
   to time and range are what (a) asks for.
   (c) A record that says which direction is space for O, which decides between the massless and the massive reading of
   link 7. [Register](../../../../../docs/registers/OBSERVABLES.json): PR-156, PR-87 (Open); PR-157, PR-160, PR-162,
   PR-52 (Partial).

## The premises

- PR-156 (Open), PR-157 (Partial), a free body with one mass for rest energy and inertia: the free-body test stops one
  mechanism, translation of a settled single by native operations, on Levels 1 and 2. Its alternative, a load difference
  that travels through ordinary contacts before settlement, reads relay for a launched code stock with a held reference
  ([one body or a relay](../experiments/one_body_or_relay/README.md)); for one load of a double it is not decided, and a
  second displacement of the difference is not on record. Lean
  [`shell_selects_offset`](../premises/free_body/FreeBodyCensus.lean) fixes the mass term once kinetic increments at
  several momenta exist.
- PR-160, PR-52 (Partial), clock and ruler on the same events: the cell clock and the record rulers exist separately,
  and the rulers give ranges without a bearing. Light of the declared construction gives one clock, ranges and
  bearings on the same stations of the complete small spheres, with the step per tick declared (link 3). On the
  complete Level 1 sphere an exact reduction predicts an arrival
  probability of 0.681742 against 358,054 of 524,288 direct launches under a declared exposure ([sphere
  record](../row_30/PORT_GRAPH.md)). A clocked dispersion on that sphere: not yet shown.
- PR-162 (Partial), ports as directions of space, and the transverse winding: on the declared array the choice-ledger
  test reads FAIL for ω₀ as an output of the law and OPEN for which direction counts as transverse.
- PR-87 (Open), the radial map of link 6: not yet shown. Register row `ow-30-klein-gordon` (Partial) lists no premises.

## The experiment

**E30-A, which direction is space (link 8c).** Record sought: a ruler-and-bearing record that fixes the transverse
direction of the array as a direction of O's space or as an internal register, the choice on which the mass term of link
7 turns. Preparation: the record's strip packet ([packet code](../row_30/cell_readings.py)) with templates tilted to
η = 2 and the same longitudinal envelope. O holds the dimer clock; the receivers read the occupied column and row on
every copy after 1,024 dimer ticks. Comparison: the transverse drift. A massless cone in two directions predicts a drift
along the two-dimensional offset from the valley; an internal register predicts none. Controls that can fail: the η = 0
packet has to return +8.98428 columns with no transverse drift, and ordinary service has to stay at +0.001. Exact
probabilities beside the row 30 record; under a minute per setting.

**E30-B, dispersion of a mover on one clock and ruler (links 8a, 8b; serves rows 02, 03, 21).** Record sought: the
kinetic increments at several momenta that `shell_selects_offset` and
[`mass_shell_increment`](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L34) consume. A
mover comes first. That step ran on the 136 signed launches of the complete Level 1 sphere
([one body or a relay](../experiments/one_body_or_relay/README.md)): through the joined-seam reunion projector the end
owner of a launched code stock reads at most 1/25, the value of an independent stock, and the launch owner reads 1, a
relay. For link 8(a) a mover is not yet shown, and the deciding record is a second step of one stock under the law's
own process.
Then on the complete Level 1 sphere (80 owners, 960 ports): O, owner 0, reads ω by Ramsey quadratures on its two-fringe
clock against a parked reference; three receivers placed by O's ruler read the spatial phase; O fits two momenta,
predicts the third and compares the slope with a limiting speed. On the declared field construction the light of link
3 gives one on the same stations. On the law's own signal E21-A supplied none ([signal
race](../experiments/signal_race/README.md)): its neutral stock is a booked transport whose time is the booking
calendar. The record that would give one is the two-way time of a freely evolving stock under exchange exposure at those
stations ([signal cone record](../row_21/signal_order/SIGNAL_CONE.md)). Controls that can fail: ordinary primary
service leaves the stock at home; a field-only pulse and an instrument-driven guide have to give a different relation;
journal versions as clock with hop counts as ruler have to reproduce the recorded failures; reassigned mouths change the
predicted levels ([sphere record](../row_30/PORT_GRAPH.md#can-every-owner-use-the-regular-screens-spectral-map)). Exact
single-excitation evolution; minutes.

## The challenge

The wording names an energy–momentum relation for propagating matter. A reading of the row takes the rest frequency ω₀
as owned by a thing that travels through a given space. On the declared array the same frequencies read as a massive
wave along one direction or as a massless wave in two, according to which direction the observer's ruler counts as
space. Ordinary physics knows this as the Kaluza–Klein reading, in which momentum along a compact direction appears as
mass. So the row is decided by records of an observer, a clock, a ruler and a bearing, and a rest frequency belongs to
the excitation once the direction it winds along is no direction of that observer's space. The Klein–Gordon equation of
a programmed instrument, on a chart with three directions that the instrument supplies, is no explanation of the law's
own matter.

## Answer to OpenWave

Row 30 asks for ω² = c²k² + ω₀² for propagating matter, with space and time read independently. In an OPH universe an
observer reads ω on its cell clock and k across receivers that its own ruler has placed. Proved: on a programmed scalar
instrument the walk converges to the Klein–Gordon equation on a flat chart with three directions, with explicit band and
clock errors, and every finite menu of readouts of a free field has a smooth description with one time and three space
directions. Measured on a declared periodic array of the law's bonds: a neutral stock propagates, and every transverse
winding gives the relation to leading order, with ω₀ set by the winding the preparation chose. Measured on the declared
field construction of the complete small spheres: light gives one clock, ranges, bearings and one limiting speed for the
slope, and measures two directions of space on a closed sphere; a strict pair, which stays where it is born, gives one
frequency at zero momentum, which is no dispersion. Not yet shown: the same relation from the law's own records, that
is an excitation that the law itself moves, timed and ranged by one observer, with a record that fixes which direction
is space.
