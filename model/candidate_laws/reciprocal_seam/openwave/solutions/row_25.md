# Row 25 · Beta decay with parity violation

**Well-posed on observer records.** Official requirement ([OW-25](../../../../evaluation/openwave_criteria.json)):
"Resolve neutron decay into a proton, an electron and an antineutrino, and measure parity violation."
[All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`. Row record:
[row 25](../row_25/README.md).

## The observation

Physicists read neutron decay in two ways. A cold neutron beam passes a proton trap, and the counted protons per
neutron flux give the decay rate; ultracold neutrons stored in a bottle and counted after different storage times give
the same lifetime, near 880 s. The decay products are read in coincidence: a proton and an electron from one decay
volume, the electron's spectrum ending near 782 keV, and the missing momentum assigned to an antineutrino. Parity
violation was first read by Wu and collaborators (1957): ⁶⁰Co nuclei polarized at millikelvin temperature emit more
electrons against their spin than along it, and reversing the polarizing field, which is the mirror image of the
apparatus, changes the count rate in a fixed detector. With polarized neutrons (PERKEO) the electron asymmetry relative
to the neutron spin reads about −0.12.

The same observation in an OPH universe has these records:

- **Decay.** A herald owner records a neutral composite of three colours with a light-flavour record and starts its
  calibrated clock. Receivers record a +1 composite with the proton record, a −1 stock with the electron record and a
  neutral, all joined to the herald by receipts.
- **Mirror.** Two observer groups run mirror-image apparatus: group 2's preparation and analyzer settings are the
  reflected copies of group 1's. Both groups read counts in their analyzers on their own clocks.
- **Joint record.** Parity holds on a construction exactly when group 2's records equal group 1's records after the
  reflection is applied to the settings. Parity violation is a count difference between the two groups, as in Wu's
  field reversal.

## The chain

1. **An all-left internal representation.**
   [`thm:matter-image`, flagship L2043](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2121);
   Lean [`OPH.ExteriorSelection.selection_unique`](../../../../../Lean/Screen/ExteriorSelection.lean#L101) and
   [`conj_exchanges_survivors`](../../../../../Lean/Screen/ExteriorSelection.lean#L112): exactly two chiral anomaly-free
   masks exist and conjugation exchanges them. **Proved.** On the tested law the Y⁵ sums read +0.500 (99%: 0.250 to
   0.752) on odd fillings and −0.607 (−0.809 to −0.403) on even fillings at Level 202
   ([Standard Model candidates, line 66](../../particles/standard_model/README.md)). **Measured.**
2. **The charged current acts on doublets only.** Lean
   [`OPH.ChargedCurrentDictionary.charged_selection_rule`](../../../../../Lean/Screen/ChargedCurrentDictionary.lean#L319)
   and [`charged_annihilates_singlets`](../../../../../Lean/Screen/ChargedCurrentDictionary.lean#L338): a nonzero charged
   coupling exists exactly between the two components of a doublet. **Proved** on the committed grammar. One booked π/6
   port pulse links the neutral and −1 components and the +2/3 and −1/3 components: 1,123,668 charge changes in 25.17
   million weak-doublet measurements, none in singlet controls
   ([Standard Model candidates, line 40](../../particles/standard_model/README.md)). **Measured** (booked pulse).
3. **Handedness is a separate record.**
   [Particle paper L241 to L248](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L243):
   anomaly cancellation forces one net chiral count k; three generations and two generations plus one mirror both have
   strength 12 and rank 45, and telling them apart requires a handedness-sensitive measurement. **Proved.**
4. **First open link: a record that changes under reflection.** The open item is whether the complete native law carries
   a comparison whose outcome changes when every setting is reflected. A first step on the twelve port generators
   H_p = P_p − Q_p alone ([specification, item 4](../../SPEC.md); frames from
   [`oriented_cell_frames`](../../../../experiments/joined_seam/current_epoch.py), built as in
   [`make_tables.py`, lines 16 to 31](../../coupled/make_tables.py)): port inversion p ↦ −p, the involution
   [3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8], has no unitary implementation on the five-level code (an exact linear solve
   gives a solution space of dimension 0) and a two-dimensional space of antiunitary ones. Inversion of the port frame
   acts on the code only together with complex conjugation. This is a diagnostic of the computation: the strict write,
   the collar, the seam flux and the π/6 contact angle are not included, so it decides nothing about the law. The
   [mirror comparison of one native strict birth](../experiments/mirror_birth/README.md) includes them on two owners
   and one seam and stops one mechanism there. A mirror copy reverses the port labels, the analyzer axes, the turn
   axis, the collar orientation, the flux sign and the sense of every turn. With all of these reflected, the strict
   write, the booked exchange and the booked port turns give the mirror group the readings of the native group at
   every setting, under the two reflections that admit a code map, for both placements of the double and on the 157
   registered turn trials. A mirror arm weakened in one setting reads a difference on 144 and on 44 of those trials.
   As diagnostics of the computation, port inversion has no code map once the code charge reader, the strict write
   and the exchange are included, and the two reflections through the electric axis have an antiunitary one that
   leaves collar and flux records unchanged. The quantized field of the
   [declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) adds non-real
   amplitudes: the vacuum overlap and phase advance of a strict pair, which its phase and quadrature readers read
   ([pair field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field);
   Fock controls in [evidence entry E09](https://ldc.floatingpragma.ai/evidence.html#E09)), and the
   commissioned phase gate of the pair readers, whose readings are unchanged when every gate is inverted
   ([bay census](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/bay_census)). With the
   readers' reference phases held, a mirror copy that reflects the owners and reverses every face orientation
   (C → −C and b → −b, every seam reading moved to its mirror seam) takes the field step b′ = b − (h/A)CᵀE,
   E′ = E + hCb′ to itself and keeps its conserved form Q = EᵀE + bᵀAb − h bᵀCᵀE. The pair's phase and visibility
   depend on ‖d_G‖² and on squared mode couplings, and the two-pair conditional phase on inner products of
   displacements, all of which the copy keeps. So the field gives no reflection-odd record by itself. This structural
   observation does not cover a reading that sets the field's phase, which keeps its sense in the copy, against a
   booked port turn that the copy reverses through the antiunitary code map above. Whether the law's own records
   change under reflection on a complete sphere, through an unbooked operation of fixed spatial sense or a non-real
   write amplitude, is not yet shown. **Open.**
5. **The internal grading attached to spacetime spin and handedness.** PR-47 (Open); register `chirality` is
   Conditional. [`sec:rs-spin`, fragment L337](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L558):
   205 Level 13 pair readings reject the weak axes as spatial spin axes. **Open.**
6. **An identified neutron.** A neutral three-colour composite with a light-flavour record (rows 13 and 14) in one family
   rate class ([row 11](row_11.md), link 4). The reference substitution control parks a supplied +1 three-colour stock
   beside a strict formation and reproduces the charge readings +1, −1 and 0 with no neutron
   ([row 25](../row_25/README.md)): **measured** control. The identified parent: **open**.
7. **A free decay with energy accounting.** The charged-current transition of [row 24](row_24.md), link 5, and the
   ledger of [row 8](row_08.md) and [row 9](row_09.md). **Open.**
8. **The effective description.** **Standard**: a left-handed charged current between a neutron and a proton, with
   left-handed lepton doublets, gives the electron asymmetry relative to the neutron spin and a count difference under
   reversed polarization (Lee and Yang, 1956; Jackson, Treiman and Wyld, 1957).

## The premises

| Premise | Register and status | First exact tests |
| --- | --- | --- |
| A parity-odd record of the native law | No register row; feeds PR-47 | [Mirror comparison](../experiments/mirror_birth/README.md): one mechanism stopped on two owners and one seam; the quantized field of the declared construction adds none by itself (link 4); not yet shown |
| Spin and chirality attached to the matter grading | PR-47, Open; chirality, Conditional | Not tested |
| Conjugation of the full process | PR-178, Partial | [Row 8](row_08.md), link 1, on the weak defect |
| An identified neutron and proton | Rows 13, 14 | Not tested |
| Light neutral product | `ow-09-neutrinos`, Partial | [Free body](../premises/free_body/README.md): lightness not yet shown |
| The row | `ow-25-beta-decay`, Open | Not yet shown |

Register: [observables](../../../../../docs/registers/OBSERVABLES.json).

## The experiment

**Mirror comparison of one native strict birth (decides whether the native law carries a record that changes under
reflection; a precondition of PR-47 and of the "two plus a mirror" distinction of link 3).**

- Construction: two owners joined by one seam, a double at one end and a vacancy at the other. Each owner is a full
  twelve-port cell with its five-level code, the pinned electric strict write with its oriented collar and flux shift,
  booked exchange and the source-free face step. The mirror arm is the reflected copy: every port relabelled by the
  reflection that fixes the seam, the collar orientation and the flux sign reflected, every analyzer reflected, and
  the sense of every booked turn reversed. A reflection reverses the sense of a rotation, so the copy of a turn of
  exposure t at a port is the turn of exposure −t at the reflected port.
- Observers and readings: the two endpoint owners read the collar sign, the signed flux change and their weak readings
  on all 24 internal analyzers and the 12 port-frame analyzers; a third receiver reads the delivered half. The mirror
  group reads the reflected settings.
- Exact step: solve for a unitary and for an antiunitary map on the code, with its induced map on collar and flux
  records, that takes every native operation to its reflected copy. Extend the port-generator step of link 4 to the
  strict write, exchange and face step and report both solution spaces.
- Joint record: the complete outcome law of the native preparation against the reflected outcome law of the mirror
  preparation, in exact probabilities over the strict write's completed terms.
- Controls that can fail: a reflection-invariant preparation must give zero difference; a planted chiral term must give a
  difference that the readers resolve; a mirror arm weakened in one setting must give a difference. Design note: the
  design also named a changed law that exchanges the roles of the two Galois-conjugate frames (5 − √5 and 5 + √5),
  keeping alphabet, routing and symmetry, and expected it to reverse the sign of any parity-odd record. That
  expectation had no basis: the two frames give the same orientation on all 20 faces of the cell, so the exchanged
  law keeps the sense of every turn and is no mirror image of the registered law. It ran as a changed law that the
  reader resolves. This weakens the design of that control and leaves the result as it is.
- Outcome: exact equality at every analyzer is a finite obstruction to a parity-odd record on this construction; a
  difference names the record that carries handedness, and its attachment to spin belongs to PR-47.
- **The exact part ran** ([record](../experiments/mirror_birth/README.md)). One mechanism is stopped on two owners
  and one seam: the strict write with its collar and flux shift, the booked exchange and the booked port turns give
  no parity-odd record. Static record: under the two reflections that admit a code map, for both placements of the
  double, three readers and 1,296 analyzer pairs, 0 of 258,752 entries differ between the two groups. These entries
  are instances of one identity: the registered write has real amplitudes in the code basis, and the two reflections
  have a diagonal antiunitary code map. Turn records: with the turn sense reflected, 0 of the 157 registered trials
  differ, for both reflections and both placements, where a mirror arm with unreflected weak axes differs on 144
  trials and one with two exchanged ports on 44. An arm that keeps the exposure sign differs on 24 of 24 single turns
  and on 120 of 132 ordered pairs (for one turn, equal signs with probability 0.287337 against 0.712663). It equals
  the native arm with every turn inverted: it compares a turn with its inverse and is no parity-odd record. A phase
  planted between the two weak terms of the write is resolved by the pair-and-link meter alone (1,104 of 9,952
  entries); the sharp and the unread reader resolve no relative phase. No spin record was read, so the result bears
  neither on PR-47 nor on row 06.
- Where and size: the exact part on two owners and one seam ran in minutes. The third receiver, which needs a second
  seam, did not run. The complete Level 2 sphere (320 observers, manifest SHA-256
  `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`) in the
  [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider) did not run; there the mirror copy
  also reflects the slot order of the gateways and the pointed charts, and with the declared field included it
  reverses every face orientation and every magnetic reading. It precedes any Level 202 claim.
- Serves the `chirality` observable and row 06, which also needs spin attached to the observers' spatial records.

## The challenge

A reading of the row takes "parity violation" as a property of a background space with a reflection in it. No experiment
reflects space. Wu's group reversed a field, and every parity test compares two apparatus arrangements that are mirror
copies of each other. OPH makes that explicit: a mirror is a correspondence between two observer groups' settings, and
parity violation is a difference in their counts. "Neutron" is likewise a composite that observers identify by records
(neutral, three colours, a light-flavour record).

## Answer to OpenWave

The row asks for neutron decay into a proton, an electron and an antineutrino, and for a measured parity violation. In
an OPH universe the decay is a herald's record of an identified neutral composite joined to receivers' records of the
three products, and parity violation is a count difference between two observer groups whose apparatus are mirror
copies. On the Reciprocal Seam law the all-left internal representation is proved and measured, and the charged current
acts on doublets only (proved). Whether the law's own records change under reflection is not yet shown. One mechanism
is stopped: on two owners and one seam the strict birth, the booked exchange and the booked port turns give two
groups with mirror-copy apparatus the same readings at every setting, where the copy reverses port labels, analyzer
axes, collar orientation, flux sign and the sense of every turn. The quantized field of the declared construction adds
non-real amplitudes that are even under reflection: a mirror copy that reverses every face orientation has the same
field step, the same pair phases and the same two-pair phases, so the field adds no reflection-odd record by itself.
The next records are an unbooked operation of fixed spatial sense or a non-real write amplitude, and the same
comparison on the complete Level 2 sphere with the field included. The identified neutron, the free decay and the
attachment of handedness to spin are not yet shown.
