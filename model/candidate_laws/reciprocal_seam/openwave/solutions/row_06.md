# Row 06 · Spin ħ/2

A calibrated sequence of exchanges realizes 120 signed rotations on each of three charged lines. The pulse sequence supplies the angle assignment. The direct third incident exchange loses at least 11/36 from the prepared pair. No transfer of a measured angular momentum unit to a released carrier follows. [Spatial turn and control](../../particles/standard_model/charged_lepton_comparison/spatial_spin/README.md)

Two separately identified negative stocks reached a nominated pair of receivers in 994,829 of 4,194,304 simulated trials. Two alternative exchange laws with a minus sign predicted zero at every exposure on this filled junction. [What carries the minus sign when two charges exchange?](../row_07/filled_junction/README.md)

**Well-posed observation with a mechanism clause.** The requirement names the field of the electron state as the
carrier of the angular momentum. Official requirement ([OW-06](../../../../evaluation/openwave_criteria.json)):
"Measure angular momentum of magnitude ℏ/2 carried by the field of the same electron state." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`, radius-7,904 manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Row record: the
[electron decision record](../row_02/defect_comparison/electron_decision/README.md) with its
[spin readings](../row_02/defect_comparison/electron_decision/spin_measurement/weak-lift.json). Exact test of the
open premise: [spin and exchange](../premises/spin_and_exchange/README.md).

## The observation

No instrument reads angular momentum "in the field" of an electron. Physicists read four things.

1. **Two outcomes on every axis.** A Stern-Gerlach magnet splits a beam of silver atoms into two spots (1922).
2. **The half-angle law.** The second of two analyzers, turned by θ, passes with probability cos²(θ/2).
3. **One unit per flip.** Reversing the magnetization of an iron rod turns the rod (Einstein and de Haas): each
   reversed electron hands over one unit ħ, the step from +ħ/2 to −ħ/2.
4. **A sign after a full turn.** A neutron spin turned once in one interferometer arm inverts the fringe (1975).

In an OPH universe **P** prepares one charge-identified excitation, the lower weak single that source 1431127786
delivers to observer 1431127787 on footprint 4293383343, and a parked copy as phase reference. **R**, the receiver,
holds three calibrated directions of its own (its sky; on one cell twelve bearings) and points a two-outcome analyzer
along any direction of that sky. The three owners facing R's gateways read the charge on the closed cut around R.
They compare: (i) two outcomes on every axis; (ii) the flip probability sin²(θ/2) when the analyzer is turned by θ
about an axis perpendicular to it, (5−√5)/8 and (5+√5)/8 at one and two turns of 72°; (iii) a turned arm against the
parked arm after one and two full turns of R's chart; (iv) charge −1 on the cut in every branch. All are probabilities
on R's records; no duration enters. The magnitude is the eigenvalue ½, in units of ħ, of the generator of R's turns.

## The chain

The chain runs from one observer's records to a two-valued reading. Its first open link is link 5.

1. **proved** *An observer has a sky.*
   [Flagship `thm:rank-three`, L1299-1311](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1299):
   the slow response of a cell has exactly three directions, on which the sixty proper carrier maps act faithfully and
   isometrically (Lean [`selected_band_action_faithful`](../../../../../Lean/Screen/PortGramA5Isometry.lean#L115)).
   [`thm:source-causal-precursor`, L1539-1566, F2](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1560):
   unit directions, S² and future null rays are equivalent (Lean
   [`futureNullRayEquivCelestial`](../../../../../Lean/Geometry/CelestialNullCone.lean#L123)). Holds in one cell; as
   decoded space it consumes the realization map M1
   ([L3240-3242](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3240)), open. Beyond one
   cell the field of the [declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres)
   is a free wave sector with two spatial directions on a closed sphere. A field in three spatial directions needs an
   additional localization map, and a screen with F − 1 canonical pairs preserves at most F − 1 independent pairs
   ([E16](https://ldc.floatingpragma.ai/evidence.html#E16)). On that description the turns of an observer's sky have
   one axis, and no pair of spatial turns fails to commute. The three directions of this link are those of one cell.
2. **standard, imported; finite part proved** *The group of the sky and its two-valued lift.*
   [Flagship `eq:lorentz`, L1535-1542](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1535):
   Conf⁺(S²) ≅ PSL(2,ℂ) ≅ SO⁺(3,1), "imported and not source-derived"
   ([microphysics paper L2673-2676](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L2673)).
   The rotations of R's sky are the subgroup SO(3) that fixes R's frame. A ↦ (H ↦ AHA†) maps SL(2,ℂ) onto SO⁺(3,1)
   with kernel {±I}, and SU(2) onto SO(3): a sky point is a rank-one matrix ξξ†, which fixes its two-component
   coordinate ξ up to a phase, and with a tangent direction up to a sign (Penrose and Rindler, Spinors and
   Space-Time). Lean holds the model ([`det_toMatrix`](../../../../../Lean/Geometry/CanonicalLorentzModule.lean#L100)),
   a Lorentz-valued cocycle of chart overlaps as a declared contract
   ([`LorentzOverlapCocycle.act_cocycle`](../../../../../Lean/Geometry/LorentzOverlapCocycle.lean#L108)) and the
   cover of the sixty rotations
   ([`slToPort_ker`, `slToPort_neg_one`](../../../../../Lean/Screen/SL2F5PortCover.lean#L65)); none covers SL(2,ℂ).
3. **proved, then standard** *Records fix a description up to phase.*
   [Flagship `thm:born`, L1151-1171](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1151):
   every record probability is a trace;
   [particle paper, "Classical records select no coherent phase", L343-349](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L343).
   Two descriptions of one public history
   ([`thm:confluence`, L977](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L996)) whose sky
   charts differ by a rotation agree on every probability, so the map between them is unitary up to phase and
   rotations act through SU(2) (Wigner; Bargmann; Weinberg, The Quantum Theory of Fields, vol. 1, ch. 2). On an
   irreducible record space the full turn is (−1)^{2j}: two values.
4. **standard** *Two levels force the sign.* The sixty rotations have no two-dimensional irreducible representation.
   Their cover has two: 2, with Bloch vector in the slow band (R's directions), and 2′, with Bloch vector in the
   conjugate band; both have full turn −1, and 2′ first occurs inside spin 7/2 (character table of the binary
   icosahedral group; the [exact test of this premise](../premises/spin_and_exchange/README.md) decomposes every
   record space into its nine characters). So a two-level record at fixed charge that follows R's directions has
   full turn −1 and magnitude ½. The analyzer names the type: flip probabilities at two turns and one turn of 72°
   have ratio (3+√5)/2 = 2.618 for 2 and (3−√5)/2 = 0.382 for 2′.
5. **open (first open link)** *Such a record on the charge-identified excitation:* two levels at fixed charge on which
   the rotations of R's sky act, independently of the internal currents. The stack takes it as a premise: the
   spin-doublet premise of
   [`prop:defect-statistics`, L114-120](../../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex#L114); the
   commuting actions on ℂ²⊗ℂ¹⁵ with "physical-spin central element −I on all thirty states" and the test they have to
   pass ([gauge paper L600-621](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L600));
   the Weyl fields in the hypothesis of
   [`thm:hypercharge`, L1104-1117](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1104).
   "On that law the spin doublet is a premise"
   ([particle paper L107-110](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L107)), and
   "a conjugate scalar doublet has the same internal numbers"
   ([flagship L1970-1972](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1970)). Lean
   [`InheritanceMatrix`, row 2](../../../../../Lean/QFT/InheritanceMatrix.lean#L43): the finite observer net carries
   no symmetry-group action. To be proved or measured: a lift of the overlap cocycle to SL(2,ℂ) that acts on this
   excitation at fixed charge with type 2. [Experiment E06](../experiments/sky_turn/README.md) stops one mechanism for
   it on one cell and on the 43-unit chamber: the booked transport of the cell's stocks by a port map, with R's
   analyzers fixed and the code held. A booked exchange has amplitude one by declaration, so every word acts on sharp
   records as a permutation: the two orders of two perpendicular half-turns and the certificate word of the central
   element read +1 with the field held, where a planted link sign registers through the same reader. A recharting that
   acts on the code, a turn with compensating link phases and turns of R's decoded directions over several cells lie
   outside the stopped mechanism.
6. **proved, measured** *The sign that one cell carries is the weak one.* The full turn of the carrier's rotation
   cover acts on the code as diag(1,1,1,−1,−1) = e^{iπ·6Y}
   ([flagship L2342-2344](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2342)). Lean
   [`hCube_trivial_on_realized_weights`](../../../../../Lean/Screen/Z6Descent.lean#L99): the weak centre equals the
   hypercharge half-turn on every realized weight;
   [`no_universal_fermion_minus_one`](../../../../../Lean/Screen/Z6Descent.lean#L106): no central element is −1 on
   all five matter multiplets. A record invariant under weak rotations has mean charge Y, and the weak doublets have
   Y = −1/2 (L), +1/6 (Q), +1/2 (H) (gauge paper `thm:hypercharge`): odd multiples of e/6. The
   [exact test of this premise](../premises/spin_and_exchange/README.md) finds this on the law: on one cell, under the
   declared rechartings (120 lifts, a declared intervention), booked moves or both, every invariant record with full
   turn −1 has mean code charge an odd multiple of e/6 and none sits at −e. Measured: the weak analyzer turns 144°
   per turn of 72°, ratio 0.3848 (joint 99%: 0.364 to 0.406) against 0.382 and 2.618
   ([weak-lift record](../row_02/defect_comparison/electron_decision/spin_measurement/weak-lift.json)); address
   patterns at fixed charge read +1 after a full turn (11,661 bright, 0 dark,
   [transport record](../row_02/defect_comparison/electron_decision/spin_measurement/transport.json)). So the weak
   pair as a whole carries the weak sign. That sign marks weak doublets and no spin: it is +1 on the charged singlet.
   The spatial sign is −1 on all five multiplets and sits at fixed charge −e, an even multiple of e/6. An electron's
   chiral halves differ in the first and share the second. The commissioned link and phase readers of a strict pair
   ([bay census](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/bay_census)) give exact
   Born probabilities on the pair's two-level code, certified on every strict birth of the complete Levels 1 to 4. Over
   51 preparations the observer protocol reads phase 1 at birth, link 1/2 and a third read of 3/4 on all 4,683 strict
   pairs ([E17](https://ldc.floatingpragma.ai/evidence.html#E17)). That code is the internal weak pair of this link,
   whose full-turn sign marks weak doublets and no spin, so these readers hold no spatial-spin record.
7. **standard, conditional on link 5** *The clause on the carrier.* The named mechanism needs a derived field whose
   contribution supplies the ½. One candidate is the effective spin-½ field itself: the excitation is a quantum of
   it, J generates its sky rotations, and at rest ħ/2 is the circulating momentum density of the wave field
   (Belinfante 1939; Ohanian, "What is spin?", 1986). The other is the seam field: a charge whose transport around
   the twenty faces of R's sky returns loop phases that sum to 2π carries its half unit as a flux (the full turn is
   (−1)^k on a port space of flux k,
   [fragment L106-108](../../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex#L106)). Neither is on record.
   The first consumes link 5. For the second, the registered exchange has unit amplitude, and the loop reader of
   [row 05](row_05.md) reads no phase on the tested face
   ([exact test of that premise](../premises/seam_field_on_matter/README.md)). Reading (e) of
   [experiment E06](../experiments/sky_turn/README.md) carries the charge once around each of the twenty faces by
   booked exchanges: the loop phases sum to 0 under the field-held reader, a commissioned joint reader, and a planted
   unit of face flux reads 2π through the same reader. With sharp flux words no loop phase is read. Beyond one cell
   the quantized field of the declared construction is a free wave sector with two spatial directions, where its
   angular momentum has one axis, so it can supply no half unit that reads two outcomes on every axis. The field route
   of the clause therefore rests on the three directions of one cell.

## The premises

Register ids refer to the [register of observables and premises](../../../../../docs/registers/OBSERVABLES.json).

- **PR-47** spacetime Spin and fermion-chirality attachment: Open, derivable; `ow-06-angular-momentum` and
  `spin-statistics` are Open. The [exact test of this premise](../premises/spin_and_exchange/README.md) stops one
  mechanism on one cell; excitations over several cells and rotations of a larger region are outside its domain.
  [Experiment E06](../experiments/sky_turn/README.md) stops a second mechanism on one cell and on the 43-unit chamber,
  the booked transport of the stocks by a port map with the code held; a recharting that acts on the code, a turn with
  compensating link phases and coherent records of the seam flux are outside its domain.
- **M1** with PR-52 (Partial) and PR-164 (Open): R's directions as decoded space beyond one cell, and calibrated
  bearings ([flagship L3082-3088](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L3082)).
  The declared field travels at c·tick = h√(3/2)Δ to leading order in every direction of a regular patch, and 48
  paired pulse tests read its predicted signed response ([E20](https://ldc.floatingpragma.ai/evidence.html#E20)). For
  ranges and bearings the remaining link is the experiment that reads them with a stable angle estimator on the
  complete sphere.
  The declared field is a free wave sector with two spatial directions; three directions beyond one cell need an
  additional localization map ([E16](https://ldc.floatingpragma.ai/evidence.html#E16)).
- **PR-59** exterior grammar behind the hypercharges: Demonstrated, declared.
- The [criteria file](../../../../evaluation/openwave_criteria.json) holds no note of this law for OW-06.

## The experiment

**E06, link 5: the sky turn at fixed charge.** The exact test of the premise read the records of one cell under the
declared rechartings and booked moves with the code charge reader. This test books a turn of the observer's sky as a
transport of the cell's stocks, with the code held, and reads it on R's analyzers, path meter and seam register. It
addresses the spin-doublet premise of `prop:defect-statistics` in the form
the gauge paper asks for
([L618-621](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L618)):
rotations identified on R's own directions, independent of the internal currents. It serves [row 05](row_05.md)
(link 6 there), [row 07](row_07.md) (rotation route) and the spin clauses of rows 11, 13, 25 and 31.

- **Preparation and observers.** Source 1431127786 on footprint 4293383343 releases the lower single to R = 1431127787
  with the partner reading upper; a parked copy is the phase reference. R holds its slow-band directions, a path
  meter and every two-outcome analyzer it can apply at fixed charge; the owners on R's closed cut read the charge.
- **What turns.** The stocks of R's cell, by a booked coordinate turn
  ([`compile_rotation`](../row_02/compact_lepton_tag.py#L170)): the word of booked full exchanges moves the stock at
  each of R's twelve ports to the port the map names and writes the moved charge on the flux of the 30 internal seams.
  It is an active transport, the registered implementation of a coordinate turn. R's analyzers and the parked arm stay
  fixed. A recharting is implemented internally (premise A2,
  [flagship L2091-2098](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2091); a declared
  intervention on this law, [recharting certificate](../../coupled/gauge/atomic-rechart.json)) and acts on the code.
  Here no pulse acts on the code; readers (c) check it.
- **Readings.** (a) A fixed analyzer perpendicular to the arrival bearing, after one and two turns of 72° about it.
  (b) The path meter after k = 1 to 10 such turns. (c) Code charge and closed cut in every branch. (d) The phase of
  three analyzer filters around each of the twenty faces of R's sky, summed. (e) The loop phase of the charge itself,
  carried around each of the twenty faces with no applied field, summed: the loop reader of row 05.
- **The premise holds if** (a) reads (5−√5)/8 and (5+√5)/8, the two orders of two perpendicular half-turns read dark
  against each other on the path meter, (c) reads −1 throughout and (d) reads 2π with filters of rank one. The order
  comparison is the record that the gauge paper names
  ([L622-627](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L622)),
  and it does not depend on the lift of a turn. Reading (b) does: a turn of 72° has two lifts, with fifth powers −1
  and +1, so a record of type 2 reads 0 or 1 at k = 5. By link 4, (a) with (c) gives the sign and the magnitude only
  for a record that all sixty turns map into itself. Reading (e) belongs to the named mechanism alone: 2π if a seam
  field carries the half unit, 0 if the two-valued record travels with the excitation.
- **Controls that can fail.** A planted record of type 2 at fixed charge has to pass (a) to (d) (the exact test of
  the premise: ratio 2.618, full turn −1). The declared weak lift has to give 0.382 in (a) and to break (c): its code
  charge reads −e with probability (3−√5)/8 after the first turn. Address patterns have to read +1 in (b). A changed
  law that keeps alphabet, routing and symmetry and drops the candidate record has to lose the result.
- **On record.** The weak-lift ratio, the +1 of the address patterns, and a calculated band with supplied projectors:
  π/10 per face and sum 2π in its geometric setting, 7π/10 and 7 × 2π in its weak setting, charge reader between 1/3
  and 2/3 ([radial record](../row_02/defect_comparison/electron_decision/spin_measurement/radial.json)). The order
  comparison on file (2,846 bright, 0 dark at the free receiver,
  [orbital record](../row_02/defect_comparison/electron_decision/spin_measurement/orbital.json)) was read on a source
  without a flux register. With the registered electric exchange its two orders leave different flux words at 12 of 12
  ports: it reads 1 with the field held, and with sharp flux words 1/2, which a bare spin-½ attachment reads as well.
- **The exact part ran** ([record](../experiments/sky_turn/README.md)). One mechanism is stopped on one cell and on
  the 43-unit chamber: the booked transport of the stocks with R's analyzers fixed and the code held. On 2,880 of
  2,880 sharp records the address follows the port map with amplitude one, the code labels are unchanged on every
  term, and the closed cut reads −e before and after every word. The two orders of two perpendicular half-turns agree
  on 180 of 180 comparisons and the certificate word of the central element returns the address at 12 of 12 ports: +1
  with the field held, the declared amplitude of the booked exchange. A planted link sign reads −1 on 104 of those 180
  comparisons through the same reader, and a planted record of type 2 reads −1 on all 15 pairs. (a) and (c) hold
  together on address doublets about one bearing, (5−√5)/8 and (5+√5)/8 exactly with the charge at −e on every term,
  and they do not decide the premise: the order comparison reads +1 on every address pattern. As a diagnostic of the
  address register with the field held, no two-level record is mapped into itself by all sixty turns. The sampled
  rank-one address filters give even multiples of 2π in (d). From the registered arrival the series (b) reads 1 at
  every k because the arrival port lies on the turn axis, and it decides nothing. Not yet shown: the order comparison
  dark with (c) at −e. For the named mechanism alone, reading (e) sums to 0 with the field held, where a planted unit
  of face flux reads 2π through the same reader.
- **Where and size.** The exact part, on one cell and on the 43-unit chamber of the electron decision record, ran in
  seconds. The part on the [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider), with
  16,384 conditioned inputs per bank, did not run. With the declared unit amplitude a repetition of the booked turn
  there decides nothing. The reading to take there is R's matter reader, in phase and in quadrature, on the commutator
  loop of the two perpendicular half-turns on file from the registered arrival: two readings of 1/2 exclude a link
  phase of the seam register, and any other value names one.

## The challenge

The wording names the field of the electron state as the carrier of the angular momentum. The reading behind it is
natural: a classical wave with circulating energy carries angular momentum. In ordinary quantum field theory the
electron is a quantum of its field, only the total angular momentum exchanged with an apparatus is read, and its
division into field and matter parts depends on the description. OpenWave requires no named mechanism and scores the
reading; a reading earns a mark only where it comes out of the law's process
([readings, routes and theorem-led rows](../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#readings-routes-and-theorem-led-rows)).

**The named mechanism.** Angular momentum ħ/2 carried by a field of the same excitation is not yet shown. It needs a
derived field whose contribution supplies the ½: the effective spin-½ field, or a seam field through which the charge
carries its half unit as a flux. Neither is on record on the tested law. Beyond one cell the declared field is a
free wave sector with two spatial directions, where its angular momentum has one axis.

**Alternate explanation.** Angular momentum is the generator of the rotations of an observer's own sky acting on its
records, and ħ/2 is the eigenvalue ½ of a two-valued record at fixed charge. This account assigns the ½ to no
carrier. It needs turns about three axes; one cell supplies them, and beyond one cell the declared field has two
spatial directions. It is a distinct claim, conditional on the open link 5. It is the OPH route to the row's reading
and claims no angular momentum carried by a field.

The two give the same two outcomes on every axis, the same half-angle law and the same sign after a full turn. They
differ in reading (e) of the experiment: 2π over the closed sky when a seam field carries the half unit, 0 when the
two-valued record travels with the excitation.

## Answer to OpenWave

The row asks for angular momentum ħ/2 carried by the field of the electron state. An observer in an OPH universe
holds three directions of its own, and the rotations of that sky act on its records through the two-valued group
SU(2), so a two-level record at fixed charge that follows those directions has magnitude ½ and returns −1 after one
full turn; this implication is proved up to textbook steps. Measured on the Reciprocal Seam law: the charge-identified
excitation reads −0.99647, its weak pair turns at twice the rate of the sky (ratio 0.385 against 0.382 for the weak
frame and 2.618 for spin ½), and its address patterns read +1 after a full turn. An exact one-cell test shows that the
sign on one cell is the weak one: every record with full turn −1 has a mean charge that is an odd multiple of e/6,
the identity weak centre = e^{iπ·6Y}, which marks weak doublets and no spin.

**The named mechanism.** Angular momentum carried by a field of the same excitation is not yet shown. It needs a
derived field that supplies the ½, and none is on record. The loop phases of the charge around the twenty faces of the
receiver's cell sum to 0 with the registered exchange and the field held, where a planted unit of face flux reads 2π
through the same reader. Beyond one cell the declared field construction is a free wave sector with two spatial
directions on a closed sphere, where a field's angular momentum has one axis.

**Alternate explanation.** The ½ as the eigenvalue of a two-valued record under the rotations of the observer's own
sky is not yet shown either: no two-level record at fixed charge −e that those rotations move is on record. It is the
record that separates a lepton from a scalar doublet with the same charges. One mechanism for it is stopped on one
cell and on the 43-unit chamber: a turn booked as a transport of the cell's stocks, with the code held, returns +1 on
the two orders of two perpendicular half-turns, the declared amplitude of the booked exchange. The turns about three
axes that it needs are those of one cell: beyond one cell no pair of spatial turns fails to commute in the
two-direction field description, and the exact readers of a strict pair read the internal weak pair, no spatial spin.
OpenWave requires no named mechanism and scores the reading. This account is the OPH route to that reading and claims
no angular momentum carried by a field.
