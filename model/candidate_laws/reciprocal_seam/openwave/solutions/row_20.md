# Row 20 · Electric force: the Coulomb potential

**Well-posed on observer records.** Official requirement ([OW-20](../../../../evaluation/openwave_criteria.json)):
"Measure an inverse-distance far-field potential sourced by one elementary electric charge. A strength claim also needs
α derived from the mechanism." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`, Level 202 radius-7,904
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Row record: [row
20](../row_20/README.md). Simulator: [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider).

## The observation

Coulomb's torsion balance (1785) reads the twist that holds two charged balls apart at separations set on a scale: an
inverse-square force. The sharper record is a null: an electrometer inside a closed charged conductor reads zero
(Cavendish, Maxwell, Plimpton and Lawton 1936), which holds for exponent two alone. Rutherford's scattering counts carry
it to the scale of the nucleus. Each rests on two readings: the response of a charge and a separately measured distance.

In an OPH universe preparer P leaves one negative unit at a named station by the registered strict birth, with a
compensating reference. Stations u and v read the potential difference V on a two-terminal meter, a declared weighting
of signed seam readings; a second identified charge carried between them reads V as a phase, with the sign of an
attraction toward an opposite charge. A ranging observer S assigns each station a range R from its own records, fixed
before V is read. They compare V between the source and each receiver, R of the same receivers, and the closed cut that
S calls the shell of range R: its crossing seams and the sum of their outward readings. The row holds when V between
shells follows 1/R₁ − 1/R₂ on shells held out of the fit.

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
2. **Whole units and Gauss on closed cuts.** Flagship `sec:whole-charge`
   ([L1851-1875](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1852)), `tab:joins` row
   "Region residue" ([L2973-2975](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2973)); Lean
   [`region_residue`](../row_01/fragmentation/Fragmentation.lean#L23),
   [`sourced_maxwell_solvable_iff`](../../../../../Lean/Screen/SeamChargeContinuity.lean#L463),
   [`preserves_budget`](../row_01/seam_field/SeamField.lean#L8),
   [`cuts_agree_iff`](../premises/choice_ledgers/SeamGain.lean). Consumes the seam rule E′ = E + Q′ − Q
   ([specification](../../SPEC.md#electric-seams), **declared**) and a preparation with DE = ρ. Gives: every closed cut
   reads the charge it encloses, and gain one alone keeps every owner's comparison balanced. **proved**; **measured**:
   cuts of six and seven seams read −1 with the charge inside and 0 after its booked exit ([flagship
   L1869-1872](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1869)).
3. **A potential that two stations read.** On one cell the time average of signed seam readings converges to the unique
   gradient field with the same divergence ([row 20 record](../row_20/README.md#why-the-mean-selects-a-voltage)); on
   larger charts a stationary circulation can stay, and the two-terminal reading (Dᵀψ)ᵀE cancels every circulation.
   **proved** on finite charts; **measured**: on six catalogue-selected Level 202 preparations the outward voltage
   agrees with 4,096 loop-erased random paths per specimen, all six means within 0.2 thirds at simultaneous 99 percent
   ([camera record](../row_20/CAMERA_VOLTAGE.md#reading-voltage-from-signed-contacts)). The meter is a **declared**
   instrument.
4. **The potential acts on a second charge (first open link; measured for static pairs on the declared
   construction).** Minimal coupling of a hopping charge, Lean
   [`monopoleCoupledAction_eq_augmented`](../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean#L360) and
   [`static_interaction_difference`](../../../../../Lean/Geometry/TransportedChargeForceLaw.lean#L743), **proved** on a
   declared action. The registered writes return the same amplitudes on all 49 sharp input columns for two field inputs
   ([row 20 record](../row_20/README.md#one-source-and-one-held-receiver)), **measured**. The exact test of this premise
   ([seam field on matter](../premises/seam_field_on_matter/README.md)): on one cell and on the smallest enrolled closed
   route of the complete Level 1 sphere, a charge that crosses a seam at once or one field step later leaves the same
   record at three seam values under a face step of unit or affine weight, and the same reader resolves a planted loop
   phase of 2⁻²⁰ of a turn. The registered face step updates sharp numbers, and the specification fixes no phase for a
   superposed field word. With the electric term exp(−i(h/2)E²) per step as that phase, the phase of a hop depends on a
   second charge through the lattice Coulomb energy, and opposite charges attract (exact, one cell). On the [declared
   construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) that phase follows from two
   stated premises: the field is quantized with the step's own bracket and one action unit κ, which fixes the step's
   implementer up to a phase in each charge sector (Stone and von Neumann), and its electric factor is local, which
   fixes exp(−i(h/κ)E_s²/2) on every seam between two faces; on a bridge seam it stays free. κ is declared (18 where a
   number is printed). Under it the static term of `static_interaction_difference`, the charge times h times the
   potential, divided by κ, is the phase per step that one strict pair gains in the field of another, and observers
   read it ([pair field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)). The
   owner of pair A reads its phase reader at its own record count and the owner of pair B reads B's word. Their
   conditional phase is exactly zero until the field's cone joins the two seams, for all 1,596 connected pairs of
   pairs on the complete Level 3 sphere and 21,945 on Level 4; after contact it grows at the Coulomb rate
   (h/κ)⟨d_G^A, d_G^B⟩, median ratio 0.9992 over 141 coupled pairs of pairs of Level 4 (quartiles 0.986 and 1.016).
   At the earlier of the two owners' last records the hit fraction of A's reader moves by up to 0.840 when B is found
   in word 1 (the 200 closest pairs of pairs of Level 4, κ = 18). Pairs of pairs
   with a pair on a bridge seam never connect. **measured** for static pairs on that construction; a carried charge
   on it is not yet run. [Register](../../../../../docs/registers/OBSERVABLES.json): PR-161 (Open).
5. **A clock and two rulers in the observers' own records.** Cell clock: (5 − √5)/2 per booked exposure on Levels 10, 13
   and 202 ([flagship L1408-1420](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1408); Lean
   [`Time.ClockComparison`](../../../../../Lean/Time/ClockComparison.lean): versions alone fix no duration). Rulers: the
   exact test of this premise ([clock and ruler](../premises/clock_and_ruler/README.md)) reads first-receipt ranges and
   chain ranges on complete spheres of Levels 6 to 8. With every gateway enrolled the chain ruler fits a flat chart with
   two directions to 0.10 to 0.21 percent. On the registered spheres both rulers miss a flat chart by 2 to 6 percent on
   average, the mean misfit alone does not tell a corner of the screen from a large face on Levels 6 and 7, and the
   chain range is no distance for a share of the pairs. **measured**. An observer with its own row holds two ranges to
   each station and no bearing. The chain range belongs to its chain length and is a range only for chains long against
   the separation. Both rulers are functions of the agreed order, and the two directions of their charts describe where
   the records are stored. Light of the declared construction is a ruler of another kind: a station reads the range of
   a source from the arrival tick of its pulse and the bearing from its own three seams, with held-out median errors
   of 7.9 percent and 10.3° on the registered Level 4 sphere and 1.6 percent and 4.5° on Level 6, at one light speed on
   Levels 4 to 7 ([light](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_light)).
   Its clock is declared, one tick per committed record. Light measures a closed surface with two directions of space.
   **measured**.
6. **On a ruler with two directions Gauss gives a logarithm.** On the regular tangent chart the potential difference
   grows as (√3/2π) times the logarithm of the range ([row 20
   record](../row_20/README.md#port-chords-and-the-direct-tangent-chart)), **proved**. **measured**: around the rank-49
   unit on the 894-station component every profile A + B/r in enrolled hops misses one of the held shells 9, 13, 17 by
   more than 0.01578186 whole-charge units, and a planted layered graph passes the same test ([camera
   record](../row_20/CAMERA_VOLTAGE.md#does-the-voltage-follow-inverse-distance)). The hop profile reads the storage
   surface: "properties of the hardware of the computation and no test of the effective description" ([flagship
   L2852-2854](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2852)). On the declared
   construction the static potential of one charge between owners is the Green function of a closed surface,
   logarithmic in the chord of the light sky with strength g: g/c² = 0.9859 ± 0.0036 on Level 4 and 0.957 ± 0.011 on
   Level 3, against 1 that planar duality expects for an even sheet (1.0013 ± 0.0002 on the regular Level 4 screen),
   measured and not proved. Two strict pairs couple as the chord to the power −1.946 ± 0.014 on Level 4 and
   −1.889 ± 0.057 on Level 3, the dipole form of that logarithm ([pair
   field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)). **measured**. With
   light as the ruler the logarithm belongs to the description that the observers' own light gives them.
7. **A description with three directions: open.** `thm:rank-three` ([flagship
   L1262-1274](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1262); Lean
   [`portGram_eq_four_p3`](../../../../../Lean/Screen/PortGramRepairBand.lean#L54)): one cell's slow response has three
   independent directions, **proved**, and "the federation needs its own observation map" ([flagship
   L1295-1296](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1295)).
   `prop:effective-lorentzian` ([flagship
   L1477-1485](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1477); spacetime paper
   `prop:smooth-effective-descriptions`,
   [L2732](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2732);
   no Lean module): for every finite menu of readouts of a free scalar field on a radial interval over the screen, a
   smooth static metric with one time and three space directions predicts them within any ε. **proved**, with the radial
   architecture **declared**; "the readouts of the law are instruments on finite registers" ([flagship
   L2994-2998](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2994)). To prove: a range that S
   reads from the law's own records, on whose shells the flux of link 2 crosses an area growing as range squared. PR-87
   (Open), PR-29 (Partial). Light of the declared construction measures two directions of space on the complete small
   spheres (link 5), and no signal along a third direction is shown; under the horizon reading of [row 28](row_28.md)
   the third direction is the size of an observer's cap.
8. **Inverse square on such shells, and the potential.** Lean
   [`RadialFluxData.inverse_square`](../../../../../Lean/Geometry/InverseSquareShellLaw.lean#L128),
   [`shell_total_eq_charge`](../../../../../Lean/Screen/LayeredDiscreteGauss.lean#L340),
   [`restField_inverse_square`](../../../../../Lean/Geometry/RestFiberShellTransport.lean#L338). Consumes shells with
   c·n² crossings, equal flux per crossing and the total of link 2; gives the mean normal field q/4πr². **proved**; the
   shell count is a declared field ("No theorem in this file identifies the layer index with a physical radius").
   Integrating gives V(r) − V(R) = q(1/r − 1/R)/4π, the row's reading: **standard** (Jackson, Classical Electrodynamics,
   chapter 1). A second conditional route is `thm:seam-maxwell-continuum` ([microphysics paper
   L1705-1750](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1705)) on a supplied Euclidean
   domain.
9. **Strength: open.** `thm:maxwell-selection` ([flagship
   L2255-2264](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2255); Lean
   [`Screen.LocalFaceMaxwellAction`](../../../../../Lean/Screen/LocalFaceMaxwellAction.lean)) leaves the coefficient κ
   free and "consumes a gauge-invariant action on seam potentials" that the law has to produce ([flagship
   L3002-3004](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3002)). On the declared
   construction the coefficient of the phase of link 4 is 1/κ, with κ declared, so the coupling of the charge unit,
   9/κ, is declared as well. The same construction ties the static strength to light: g/c² = 0.9859 ± 0.0036 on
   Level 4 (link 6). In two directions of space the square of a charge over the action unit times the light speed is
   no pure number, so the row's α is not defined on the native description. A coupling fitted to the force is no
   derivation. PR-37, PR-38, PR-39 (Open).

## The premises

- Electric seam field with gain one ([specification](../../SPEC.md#electric-seams)): declared. The exact test of this
  premise ([choice ledgers](../premises/choice_ledgers/README.md)): each owner's Gauss comparison forces gain one on
  every finite graph; that the field itself answers to a requirement written before row 01's work is not yet shown.
  Register row `ow-20-electric-force` (Partial) lists PR-54.
- One elementary charge: the −3-thirds weak stock of a strict birth. Its value rests on the gauge paper's declared
  branch Q = T₃ + Y (same record).
- PR-161 (Open): the test of link 4 stops one mechanism on one cell and the Level 1 route, a sharp seam value changing a
  matter record when the face step has a word phase affine in the word. The specification fixes no phase of a
  superposed field word under the face step. On the declared construction the quantization with κ and the locality
  premise of the electric factor fix it, and static strict pairs read each other's field (link 4); a carried charge on
  that construction is not yet run.
- PR-160, PR-52 (Partial), clock and ruler on the same events: the ruler test supplies ranges that follow the storage
  surface, and light of the declared construction supplies ranges and bearings on a closed surface with two
  directions, with the clock declared (link 5). A range in a description with three directions: not yet shown.
- PR-87 (Open), PR-29, PR-18, PR-19, PR-30 (Partial), the radial map and the shell laws on an observer's range: not yet
  shown. The exact test of this premise ([field directions](../premises/field_directions/README.md)): on gateway-only
  charts the three gateway readings of every owner sum to its charge reading (80 of 80 owners on Level 1, 320 of 320 on
  Level 2; 6,560 of 6,560 readings with charges present). The test addresses neither a measured range nor equal flux per
  crossing.

## The experiment

**E20-A, the phase of the coherent face step on a carried charge (link 4; serves rows 05, 08, 21, 31).** Record
sought: the action difference of
[`exchange_action_difference`](../../../../../Lean/Geometry/TransportedChargeForceLaw.lean#L493) as a phase on a charge
that the registered exchange carries. The declared construction supplies the decision on the phase, with coefficient
1/κ (link 4). One −e single crosses Level 1 seam 0-3 at once or one field step later at two seam values, and a
recombining reader records both quadratures. Seam 0-3 has no face on the chart of closed routes of five or six gateways and lies between
faces 0 and 1 of the declared face chart, so its electric factor is fixed there; the Level 1 bridges 0-16, 12-16, 17-19
and 45-65 are not. κ is declared, so the reading checks the construction on a carried charge and fixes no independent
coupling. Control that can fail: the planted loop phase of the exact test. Exact amplitudes; seconds. Not yet run.

**E20-B, ranged Gauss census (link 7; serves rows 26, 27, 31).** Record sought: the hypothesis `shellCard` of
[`Screen.LayeredDiscreteGauss`](../../../../../Lean/Screen/LayeredDiscreteGauss.lean#L271) on an observer's own range.
Preparation: the rank-49 sharp birth with the negative unit at 1557806150 on the radius-24 camera, and 52 matched
preparations with three colour thirds at hop 18 ([shell reader](../row_20/camera_shells.py)). Observers: S, the forming
partner 1557806151; receivers on hops 4 and 8 (calibration) and 9, 13, 17 (held), fixed by address rule beforehand.
Readings: S's range to each receiver by first receipts, by read chains where the cut certifies chains long against the
separation, and by the added two-amplitude guide (Lean
[`Geometry.RadialModeReadout`](../../../../../Lean/Geometry/RadialModeReadout.lean)), all fixed before any potential is
read; each receiver's potential against S; for every range bin the closed cut around the smaller ranges, its crossing
seams and their summed outward reading. Comparison: the exponent k of crossings against range on the held bins (2 for
the row, 1 for a surface), and the three-shell contrast with coefficients recomputed from the measured ranges. Controls
that can fail: the planted layered graph with κn² crossings has to read k = 2 and contrast zero
([control](../row_20/test_camera_shells.py)); a regular honeycomb disk has to read k = 1 and the slope √3/2π. A ruler
chosen so that the potentials fit 1/R would be a calibration and no test. Exact counts with the collider's ruler reader;
minutes. On the complete small spheres S can take the range that light gives it (link 5). Light measures a closed
surface with two directions there, and the static potential of one charge is logarithmic on that range (link 6), so
the census is predicted to read k = 1, the surface value. On the native description with two directions the inverse
range is stopped: 1/R needs a third direction (PR-87), along which no signal is shown.

**E20-C, a reading with a radial profile (link 7; serves rows 29, 31).** Record sought: the radial readout that
`prop:effective-lorentzian` consumes, two profiles at one position. On the Level 1 joined chart (2,400 internal and 105
gateway seams, face rule registered beforehand; layout as
[`physical_layout`](../row_28/layer2_predictions/same_flight/compatibility.py)): the exact rank, outside the plane of
its mouths, of a declared internal-seam reader of each receiver over the face-circulation space, with no evolution; then
the two-amplitude reading b₂/b₁ = 2cos(πr/L) with a held third. Control: a planted radial seam, which the gateway reader
of the field-directions test resolves at 36 receivers.

## The challenge

The wording names an inverse-distance far-field potential. A reading of the row takes the distance as given by a space
that exists before any ruler. On Reciprocal Seam the two rulers that observers read from their agreed records follow the
surface on which the records are stored, the light of the declared construction measures a closed surface as well, and
on a surface Gauss's law gives a logarithm. Coulomb's inverse distance is
the same law on shells whose area grows as the square of the range. The row is thus a statement about the description
with three directions and asks the law for a range reading with a radial profile. Ordinary physics agrees: the force of
a point charge falls as the range to the power of the number of space directions less one. The familiar formula with a
fitted range or a fitted coupling would be no explanation.

## Answer to OpenWave

Row 20 asks for a potential that falls as the inverse of distance from one elementary charge, and for its strength from
the mechanism. In an OPH universe two stations read a potential difference, and a ranging observer measures their range
from its own records. Proved: closed cuts read whole enclosed charges, and time-averaged seam readings define a
potential that two terminals read. Measured on Reciprocal Seam: that potential on six Level 202 preparations. Separately,
the registered ranges are derived from journal records. A logarithmic profile follows on a regular tangent-lattice
reference, not from fitting the measured voltages against those ranges. On the declared construction, which quantizes
the field with the step's own bracket and one action unit κ, the word of one strict pair changes the phase record of
another, exactly zero until the field's cone joins them, and light gives the observers ranges and bearings on a closed
surface with two directions. On that range the static potential of one charge is logarithmic, with g/c² = 0.9859 ±
0.0036 on Level 4, and two pairs couple as the inverse square of their separation, the dipole form of a logarithm. The
native description is a surface, on which Coulomb's law is a logarithm and α is no pure number. Not yet shown: the same
phase on a charge that the law carries, and a range reading with a radial profile, on whose shells the flux crosses an
area growing as range squared; with it the shell theorem returns Coulomb's potential.
