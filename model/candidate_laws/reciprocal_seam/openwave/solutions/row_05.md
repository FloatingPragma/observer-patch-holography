# Row 05 · Magnetic moment (g near two, Larmor response)

**Well-posed observation with a mechanism clause.** The requirement names internal circulation in the stationary
electron as the source of the dipole. Official requirement
([OW-05](../../../../evaluation/openwave_criteria.json)): "Measure a static magnetic dipole sourced by internal
circulation in the stationary electron, its gyromagnetic factor near two and its Larmor response."
[All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`, radius-7,904 manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Row record:
[row 5](../row_05/README.md). Exact tests of the two open premises:
[the seam field on charged matter](../premises/seam_field_on_matter/README.md) and
[spin and exchange](../premises/spin_and_exchange/README.md).

## The observation

No instrument reads a current inside an electron. Physicists read four things.

1. **Two spots.** A beam of silver atoms crossing a field gradient lands in two spots (Stern and Gerlach, 1922).
2. **Two frequencies on one clock.** One electron in a Penning trap shows a spin-precession frequency ν_s and a
   cyclotron frequency ν_c in the same field, with g/2 = ν_s/ν_c = 1.001 159 652 180 59(13). No field strength and
   no mass enters the ratio.
3. **Resonance.** A drive at the Larmor frequency flips the two-valued reading.
4. **A dipole at a distance.** The 1,420 MHz line of hydrogen is the electron's moment acting on the proton's, the
   reading behind "a static dipole field".

In an OPH universe **P** holds one charge-identified excitation: the lower weak single whose closed cuts read −1, for
instance the one delivered to observer 1431127787 on footprint 4293383343. **S** writes a calibrated face circulation
by booked loops (forward, reverse, blank), with a gradient across the reader's cell. **R** reads on its own cell
clock: (i) a two-outcome analyzer along one of its three directions; (ii) the rate ω_c at which the phase of the
charge, carried around a closed loop in S's field, advances against a parked copy; (iii) the rate ω_s at which the
phase between the two analyzer outcomes advances in the same field. They compare g = 2ω_s/ω_c, two rates on one
clock, so no duration enters. A second reader with a second excitation at a ranged separation reads the dipole, with
the same normalization of the moment.

## The chain

The first open link is link 5.

1. **proved** *Records and a clock.*
   [Flagship `thm:confluence`, L977](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L996) and
   [`thm:born`, L1151-1171](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1151), with the
   model's supply in [`tab:joins`, L3107-3114](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3107).
   R's clock reads (5−√5)/2 in native units on Levels 10, 13 and 202
   ([L1498-1510](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1498)).
2. **measured, proved** *A charge-identified excitation.* The delivered lower single reads −0.99647 (95%: −1.04501 to
   −0.95114; [flagship L1964-1965](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1964)).
   Charge moves between regions in whole units ([`region_residue`](../row_01/fragmentation/Fragmentation.lean#L23))
   and closed cuts read the enclosed unit ([`preserves_budget`](../row_01/seam_field/SeamField.lean#L8)). The unit
   rests on Q = T₃ + Y, **declared**
   ([gauge paper `thm:charge-quantization`, L1152-1165](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1152)).
3. **declared, proved** *A field that observers read.* On a declared face chart with step h the seam and face values
   obey B′ = B − hCᵀE, E′ = E + hCB′ ([specification, electric seams](../../SPEC.md#electric-seams)), the Maxwell
   recurrence. [Flagship `thm:maxwell-selection`, L2332-2341](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2332)
   (Lean [`LocalFaceMaxwellAction`](../../../../../Lean/Screen/LocalFaceMaxwellAction.lean)) selects that action among
   local covariant gauge-invariant ones; it "consumes a gauge-invariant action on seam potentials", an output the law
   has to produce ([L3210-3212](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3210)).
4. **proved, measured** *What a resting charge sources.* An exterior seam reads 0, −1/27, −28/243, −427/2187,
   −4226/19683 on five source-free waits; forward and reverse loops give opposite signs and blank gives 0
   ([row 5, L19-25](../row_05/README.md#L19)).
   [`repeated_contribution_zero`](../row_05/StationarySource.lean#L26): three equal successive magnetic contributions
   on source-free quiet waits are zero, on any finite chart. A resting point charge carries zero hopping current (Lean
   [`hoppingCurrent_rest`](../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean#L285)). So a steady dipole has
   to come from the divergence-free magnetization current CM of a two-valued moment
   ([row 5, L43](../row_05/README.md#L43)): links 5 to 9.
5. **open (first open link)** *A face value changes the record of a transported charge.* The hypothesis of the Pauli
   square: R's transports obey [Π_i, Π_j] = i q ε_ijk B_k, so a charge carried around a face returns with the phase
   q times the face value. For a declared coupling the theorems exist: Lean
   [`static_interaction_difference`](../../../../../Lean/Geometry/TransportedChargeForceLaw.lean#L743) (two routes
   differ by q times the circulation),
   [`exchange_action_difference`](../../../../../Lean/Geometry/TransportedChargeForceLaw.lean#L493) and
   [`relativeCharacterPhase_eq_closedLoopPhase`](../../../../../Lean/Screen/HolonomyInterference.lean#L172). On the
   law every write applies its flux shift "in the same term as the matter write with its original amplitude"
   ([specification, L29](../../SPEC.md#L29)), and "No operation of the law gives the code a phase from either link
   quantity"
   ([gauge paper L1267-1270](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1267)).
   The [exact test of this premise](../premises/seam_field_on_matter/README.md) finds: under the registered material
   operations matter records are identical for every sharp incident field word, and with face steps the same holds
   for every step that acts on all alternatives alike with a word phase affine in the word, on one cell and on the
   Level 1 route. With the face step at unit weight a single carried once around a face against parking reads 1, 1/2
   at three face values, and in exact arithmetic the same reader resolves a planted loop phase of 2⁻²⁰ of a turn. The
   specification states the face step on sharp values, and the unit weight of its coherent extension is a commissioned
   choice. With the electric term of a lattice gauge theory as that phase, exp(−i g (h/2)|E|²) with g > 0, the same
   readers respond to seam and face values while every sharp record of the release is unchanged. On the [declared
   construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) that choice is made: the
   field is quantized with the step's own bracket and one action unit `κ`, which fixes the step's implementer up to a
   phase in each charge sector, and the locality premise of its electric factor gives `exp(−i(h/κ)E_s²/2)` on every
   seam that borders two faces, the electric term with `g = 1/κ`. There two strict pairs with words a and b carry the
   phase aΘ_A + bΘ_B + abχ, so the word of one pair changes the phase record of the other through the field; χ(n)/n
   tends to (h/κ)⟨d_G^A, d_G^B⟩, and χ(n) = 0 for n < r + 2 field steps, with r the ring distance between the faces of
   the two seams. Fock controls agree with these formulas below 8 × 10⁻¹⁵
   ([E09](https://ldc.floatingpragma.ai/evidence.html#E09)). The remaining link is the experiment that carries a charge
   around a face on that construction and reads the commutator of R's transports.
6. **open** *A two-valued record that follows R's directions at fixed charge* ([row 06](row_06.md), link 5; PR-47).
   The invariant product σ·Π exists only for such a record: for the sixty rotations of a cell 3 ⊗ 3 holds one
   invariant and 3 ⊗ 3′ none (character table of the icosahedral group), and the weak pair turns in the band 3′.
   The [sky turn E06](../experiments/sky_turn/README.md) stops one mechanism: the booked transport of the stocks
   supplies no two-valued record for σ·Π on the address record with the field held and on sharp flux words, on one
   cell and on the 43-unit chamber. Coherent records of the seam flux were not tested.
7. **proved** *The Pauli square.* Lean
   [`pauliSquare`](../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean#L173): under
   [`CommutationHypothesis q X B`](../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean#L140),
   (σ·X)² = (X·X) − q σ·B, with coefficient exactly q
   ([`pauliTriple_coefficient_unique`](../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean#L265)). Consumes
   links 5 and 6 and a kinetic generator (σ·Π)²/2m with no separate S·B term (PR-203, open: the gauge classification
   leaves that coefficient free, [row 5, L42](../row_05/README.md#L42)).
8. **standard** *g = 2, Larmor, two spots.* Link 7 gives the moment qS/m against the orbital q/2m, so g = 2. The spin
   rate g(q/2m)B and the cyclotron rate qB/m give g = 2ω_s/ω_c on one clock, and the gradient force ∇(μ·B) separates
   the two outcomes (Dirac 1928; the Pauli equation in any quantum mechanics text). The measured excess 0.00116 is
   to leading order the term α/2π of quantum electrodynamics (Schwinger 1948); the Lean module holds no anomalous
   moment, so "near two" is met at tree level and the excess is **open**.
9. **standard, conditional on links 5 to 7** *The clause on the source.* In an effective description with a spin-½
   field the current splits into a convection part and a magnetization part ∇×M (Gordon 1928). At rest the second
   part is a steady circulating current that sources a static dipole; on the chart it is the seam current CM of
   link 4. A derived circulation of this kind is what the named mechanism needs. It is not yet shown.

With links 5 and 6 and PR-203 discharged, R records two outcomes in a gradient, a precession at the Larmor rate and
g = 2 at tree level, and the second reader records the dipole.

## The premises

Register ids refer to the [register of observables and premises](../../../../../docs/registers/OBSERVABLES.json).

- **PR-161** hopping charge coupled to the seam Maxwell field: Open. The
  [exact test of this premise](../premises/seam_field_on_matter/README.md) stops one mechanism: a sharp seam or face
  value changing a matter record under the registered material operations and a face step with unit or affine word
  phase. Under a declared electric word phase exp(−i g (h/2)|E|²), g > 0, the delayed crossing has the value
  dependence of `exchange_action_difference`. No line of the specification fixes that phase. The declared
  construction fixes it with `g = 1/κ` through its quantization and the locality premise of the electric factor.
  There a strict pair is a static two-state source whose phase reading follows the reader law, and two pairs carry a
  conditional phase that is exactly zero until the cone of the step connects their seams; on that construction the
  premise is discharged for static sources, conditional on these declarations. A transported charge was not run on
  it, and PR-161 stays Open.
- **PR-203** minimal spin coupling without a separate dipole term: Open, no test. **PR-47** spatial spin attachment:
  Open. The [exact test of this premise](../premises/spin_and_exchange/README.md) finds that on one cell, under the
  declared rechartings, booked moves and the code charge reader, no record of a charge −e stock carries a doublet at
  fixed charge. The [sky turn E06](../experiments/sky_turn/README.md) stops a second mechanism, the booked transport
  of the stocks with the code held, on one cell and on the 43-unit chamber.
- **PR-54** one action for field, current and matter: Partial. **PR-66** kinetic term and step of the temporal
  Maxwell action: Demonstrated, declared. **PR-15** clock and energy anchors: Open; the ratio g needs none.
- Register observables: `pauli` Conditional [PR-47, PR-54, PR-04, PR-203]; `ow-05-magnetic-moment` Partial on
  evidence of another law; the [criteria file](../../../../evaluation/openwave_criteria.json) records this law as
  open.

## The experiment

**E05a, link 5: the loop phase of a carried charge.** It discharges `CommutationHypothesis` of `pauliSquare` through
`static_interaction_difference`, and serves rows 05, 08, 20, 21 and 31.

- **First record: a declaration.** One sentence that fixes the amplitude of a sharp field word under the face step,
  written independently of these rows. No run replaces it, since every run implements one extension. The [declared
  construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) supplies it as a choice of
  the construction outside the specification: quantization with the step's own bracket and one action unit `κ`, one
  factor per seam and per face, and the locality assumption of the electric factor, which together give the quadratic
  electric phase with `g = 1/κ` on every seam between two faces.
- **Preparation.** The registered one-cell birth: −1 double at port 0, +1 reference at port 5, strict write 0-1, the
  charge heralded at port 1 ([row 5](../row_05/README.md)). S sets face (0, 1, 7) forward, blank or reverse with the
  booked loops of that record.
- **Observers and readings.** P holds the charge in two alternatives: carried once around the face by booked full
  exchanges, or parked. R recombines them and records the in-phase and the quadrature bit, with the joint reader
  whose translation is programmed on the blank run. The seam and face owners read the field.
- **Comparison.** R's readings at the three face values. The premise holds if the loop phase is q times the face
  value, in-phase reading (1 + cos(qΦ + φ₀))/2; four quadratic word phases give four slopes on this reader, so the
  comparison also selects the form. The electric part is read with one control bit and the matter reader: one seam
  crossed at once or one face step later, at two seam values. On the declared chart the Level 1 seam 0-3 borders two
  faces and carries the quadratic phase; a bridge seam, which lies in no face, leaves that phase free.
- **Controls that can fail.** A planted link phase per traversed seam has to move the quadrature reading (resolved
  to 2⁻²⁰ of a turn in exact arithmetic); a planted gradient phase has to leave R unchanged; a reader with the faces
  left out of its translation has to lose the planted phase.
- **Where and size.** Exact on one cell and on the complete Level 1 sphere of 80 observers, under five minutes, with
  a second implementation on the kernel of the
  [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider).

**E05b, link 6:** the sky turn of [row 06](row_06.md) (E06). Its exact part ran
([record](../experiments/sky_turn/README.md)): one mechanism is stopped on one cell and on the 43-unit chamber, the
booked transport of the stocks with the code held, which returns +1 on the two orders of two perpendicular half-turns.
The dipole, Larmor and circulation clauses are not addressed by it.

**E05c, links 7 to 9, after both:** on one excitation and one setting of S, R reads ω_s and ω_c on its own clock, and
a second reader with a second excitation at a ranged separation reads the dipolar shift on the same normalization of
the moment. Pass: 2ω_s/ω_c = 2 within the stated error. Controls: S reversed (both rates change sign), S blank (both
vanish), a planted S·B term (the ratio moves). One chamber, exact, minutes.

## The challenge

The wording names internal circulation in the stationary electron as the source of the dipole. The reading behind it
is natural: every laboratory magnet is equivalent to a current loop. Ordinary quantum theory holds no current of that
kind inside the electron: scattering finds no structure down to 10⁻¹⁸ m, a rotating charge of the classical radius
would need a rim speed many times that of light, and the moment comes with a two-valued record. OpenWave requires no
named mechanism and scores the reading; a reading earns a mark only where it comes out of the law's process
([readings, routes and theorem-led rows](../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#readings-routes-and-theorem-led-rows)).

**The named mechanism.** A static dipole sourced by internal circulation in the stationary excitation is not yet
shown. On source-free waits a resting charge leaves no steady magnetic record (Lean), and a resting point charge
carries zero hopping current (Lean). The named mechanism needs a derived steady circulation of the same excitation in
the effective description, the magnetization current of link 9, which waits for links 5 to 7.

**Alternate explanation.** The moment is the coupling of a two-valued record that turns with the observer's three
directions. With the loop phase of link 5 the Pauli square gives two outcomes in a gradient, the Larmor rate and
g = 2 at tree level, with no current of the charge circulating in space. This account is conditional on the same
open links. It is the OPH route to the row's reading and claims no internal circulation.

The two give the same static dipole reading at a distance. They differ in the ratio and in the count of outcomes: a
circulating charge whose mass moves with it gives 2ω_s/ω_c = 1 and a continuous range of deflections, and the
two-valued record gives 2 and two spots.

## Answer to OpenWave

The row asks for a static dipole from the electron's internal circulation, a factor g near two and a Larmor
response. An observer in an OPH universe records two outcomes of an analyzer in a field gradient, a precession of
that two-valued record, and the ratio of the precession rate to the orbital rate of the same charge on its own clock.
Proved: if a face value shifts the loop phase of the carried charge by q times that value, and the charge carries a
two-valued record that turns with the observer's three directions, the spin term has coefficient exactly q and g = 2
at tree level (Lean); a resting charge gives no steady magnetic record on source-free waits (Lean). Measured on the
Reciprocal Seam law: the excitation reads charge −0.99647 and sources a reversible, changing magnetic record on a
remote seam.

**The named mechanism.** A dipole sourced by internal circulation in the stationary excitation is not yet shown. It
needs a derived circulation of the same excitation, which waits for the open links.

**Alternate explanation.** The moment as the coupling of a two-valued record is not yet shown either. With the field
step at unit weight, a commissioned choice, the loop phase reads the same at three face values. The declared
construction of the quantized field fixes the face step's electric phase with `g = 1/κ`, and there the field changes
the phase record of a static strict pair; the loop of a carried charge was not run on it. The two-valued spatial
record has no deciding record: a turn booked as a transport of one cell's stocks, with the code held, supplies none,
and beyond one cell the declared field is a free wave sector with two spatial directions, in which turns have one
axis; a field in three directions needs an additional localization map
([E16](https://ldc.floatingpragma.ai/evidence.html#E16)). OpenWave requires no
named mechanism and scores the reading. This account is the OPH route to that reading and claims no internal
circulation.
