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
   [`thm:matter-image`, flagship L2043](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2043);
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
   [Particle paper L241 to L248](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L241):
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
   the collar, the seam flux and the π/6 contact angle are not included, so it decides nothing about the law. **Open.**
5. **The internal grading attached to spacetime spin and handedness.** PR-47 (Open); register `chirality` is
   Conditional. [`sec:rs-spin`, fragment L337](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L337):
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
| A parity-odd record of the native law | No register row; feeds PR-47 | Not tested; port-generator diagnostic in link 4 |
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
  reflection that fixes the seam, the collar orientation and the flux sign reflected, every analyzer reflected.
- Observers and readings: the two endpoint owners read the collar sign, the signed flux change and their weak readings
  on all 24 internal analyzers and the 12 port-frame analyzers; a third receiver reads the delivered half. The mirror
  group reads the reflected settings.
- Exact step: solve for a unitary and for an antiunitary map on the code, with its induced map on collar and flux
  records, that takes every native operation to its reflected copy. Extend the port-generator step of link 4 to the
  strict write, exchange and face step and report both solution spaces.
- Joint record: the complete outcome law of the native preparation against the reflected outcome law of the mirror
  preparation, in exact probabilities over the strict write's completed terms.
- Controls that can fail: a reflection-invariant preparation must give zero difference; a planted chiral term must give a
  difference that the readers resolve; a changed law that exchanges the roles of the two Galois-conjugate frames
  (5 − √5 and 5 + √5), keeping alphabet, routing and symmetry, must reverse the sign of any parity-odd record.
- Outcome: exact equality at every analyzer is a finite obstruction to a parity-odd record on this construction; a
  difference names the record that carries handedness, and its attachment to spin belongs to PR-47.
- Where and size: exact arithmetic in Q(√5, i) on two owners and one seam, seconds; then the complete Level 2 sphere
  (320 observers, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`) in the
  [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider) before any Level 202 claim.
- Serves the `chirality` observable and row 06, which also needs spin attached to the observers' spatial records.

## The challenge

A reading of the row takes "parity violation" as a property of a background space with a reflection in it. No experiment
reflects space. Wu's group reversed a field, and every parity test compares two apparatus arrangements that are mirror
copies of each other. OPH makes that explicit: a mirror is a correspondence between two observer groups' settings, and
parity violation is a difference in their counts. "Neutron" is likewise a composite that observers identify by records
(neutral, three colours, a light-flavour record), not an object assumed to be there.

## Answer to OpenWave

The row asks for neutron decay into a proton, an electron and an antineutrino, and for a measured parity violation. In
an OPH universe the decay is a herald's record of an identified neutral composite joined to receivers' records of the
three products, and parity violation is a count difference between two observer groups whose apparatus are mirror
copies. On the Reciprocal Seam law the all-left internal representation is proved and measured, and the charged current
acts on doublets only (proved). Whether the law's own records change under reflection is not yet shown; the first
experiment is the exact mirror comparison of one native strict birth. The identified neutron, the free decay and the
attachment of handedness to spin are not yet shown.
