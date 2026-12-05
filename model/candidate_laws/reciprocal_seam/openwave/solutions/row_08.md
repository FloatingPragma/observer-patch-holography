# Row 08 · Antimatter and annihilation

**Well-posed on observer records.** Official requirement ([OW-08](../../../../evaluation/openwave_criteria.json)):
"Observe a particle and its conjugate convert into radiation. Resolve the two- and three-photon positronium channels as
follow-up measurements." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`. Row record:
[row 8](../row_08/README.md).

## The observation

Physicists first read antimatter as a curvature: a cloud-chamber track with the ionization of an electron that bends
the opposite way in a known magnetic field (Anderson, 1932). Annihilation is read with a positron source such as
²²Na inside matter and two scintillation detectors on opposite sides. They record coincident lines at 511 keV, back
to back, and the summed line energy accounts for the pair's rest energy (the principle of a PET scanner). Positronium
is read by delayed coincidence: the 1.27 MeV start line of ²²Na against the annihilation stop. The delay histogram has
a short component with two back-to-back lines (para, about 125 ps) and a long component with a three-photon continuum
(ortho, about 142 ns); a magnetic field mixes the two.

The same observation in an OPH universe, on the tested law (radius-7,904 manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`):

- **Preparers and source readers.** The two endpoint owners of the rank-49 contact at Level 202 offsets 1557806150
  (vacancy) and 1557806151 (double). Against their declared reference (upper weak single, lower weak single) each reads
  its own relative charge (−e at the double, +e at the vacancy) and its load. After one ordinary strict service both
  read the reference charges and loads on the clearing branch, together with the strict collar receipt.
- **Remote reader.** Owner 1557806886 shares neither endpoint. It reads its seam to 1557806887 seven times at field
  ticks of the declared step h = 1/3 and subtracts the held control. These ticks are steps of a declared field chart and
  are not linked to a calibrated clock.
- **Comparison.** The endpoint owners agree that both relative charges returned together. The remote owner reconstructs
  the outgoing field energy from its own readings. Annihilation "into radiation" is the statement that the energy the
  matter records lose equals the energy that remote receivers record, on one calibrated scale.
- **Follow-on.** A bound conjugate pair with a spin record, and remote receivers that count field quanta.

## The chain

1. **Conjugate weak defects on a forced reference.** [Native channel](../row_08/NATIVE_CHANNEL.md) and its
   [verifier](../row_08/native_channel.py): the involution J complements both weak bits and reverses endpoint order;
   the signed intertwining identity holds on 16 primary and 16 full-booking columns at symbolic flux, with collar phase
   −1; among all 49² ordered input and reference assignments only (double, vacancy) and its spatial reverse have
   opposite unit excesses and a positive restore probability. Consumes the declared two-single reference; gives two
   conjugate charge readings. **Measured** (exact executable check). Physical electron and positron identity is a
   separate premise (PR-178, pc-e).
2. **Both readings clear in one ordinary contact.**
   [`sec:rs-pair`, particle fragment L99](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L99):
   the strict write has terms of amplitude +1/2 and −1/2. Gives clearing with probability 1/2. **Measured**: 161 of 302
   strict contacts on four complete spheres and 20 of 37 on the Level 202 radius-24 camera
   ([contact survey](../row_08/CONTACT_SURVEY.md)).
3. **The moved unit is a field record.**
   [`prop:rs-gauss`, fragment L251](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L251);
   Lean [`ReciprocalSeam.SeamField.preserves_budget`](../row_01/seam_field/SeamField.lean#L8). Hypotheses: strict and
   quiet repairs, booked exchanges, source-free face steps. Gives one unit of current on the contact seam. **Proved.**
4. **Field evolution.** Face chart, curl-free initial field and step h = 1/3 ([specification](../../SPEC.md#electric-seams);
   [fragment L380-388](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L380)). The
   registered face step is an update of numbers on the sharp seam and face values. **Declared.**
5. **Remote calorimetry.** Owner 1557806886 recovers (1 − R)/2 = 35/408 squared-field units, certified interval
   [0.0856404, 0.0859244], first difference +1/729 e at tick 3; the nonclearing branch is dark; of the 20 archived
   clearing branches 17 give remote responses and 14 cross the nominated receiver's threshold by tick 64
   ([radiative readout, lines 13 to 39](../row_08/RADIATIVE_READOUT.md), [contact survey, line 37](../row_08/CONTACT_SURVEY.md)).
   **Measured.**
6. **Field side of the ledger.** Lean
   [`OPH.TemporalMaxwellEvolution.energy_balance`](../../../../../Lean/Screen/TemporalMaxwellEvolution.lean#L226) and
   [`OPH.PortChargeMinimalCoupling.hopping_work_energy`](../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean#L561):
   along the scaled Ampère update driven by a hopping current the field energy moves by (q/2)⟨E_n + E_{n+1}, hop⟩ per
   step. **Proved.** Its hypothesis that the law's face update with the write current is this Ampère update is a
   **declared** correspondence, and it carries a sign: the Lean Gauss constraint counts net inflow, the law counts
   outward divergence. The module defines no energy of the charge.
7. **Material meter.** [Native channel](../row_08/NATIVE_CHANNEL.md): on H = 8(n_L − n_R)² + ½(I − S) the input reads
   65/2 and the undisturbed strict output 1, a decrease of 63/2 exchange units. Source and reference have equal load and
   charge, so the per-load offset of
   [`thm:rs-mass-identifiability`, fragment L451](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L451)
   ([`work_difference_invariant`](../row_02/native_mass_identifiability/NativeMassIdentifiability.lean#L38)) cancels.
   **Measured** and **proved**.
8. **First open link: one ledger joins the two meters.** The work of link 6 has to appear as a change of the matter
   records, which needs the seam field to weight matter alternatives (PR-161). On the coupled action this weight is
   [`OPH.TransportedChargeForceLaw.exchange_action_difference`](../../../../../Lean/Geometry/TransportedChargeForceLaw.lean#L493):
   delaying a crossing changes the action by q h E with net inflow as the Gauss convention, which is −q h E in the
   law's orientation. On the tested law three incident circulations k = −1, 0, +1 at equal field energy 77/72 give
   outgoing energies 0, 35/408, 35/102 on identical matter records ([radiative readout, lines 17 to 25](../row_08/RADIATIVE_READOUT.md),
   **measured**). The [exact test of this premise](../premises/seam_field_on_matter/README.md) gives:
   - With the registered material operations alone (repair, exchange and their inverses), matter records are the same
     for every sharp incident word.
   - The registered face step is an update of numbers. Its coherent extension, an update of sectors with amplitudes, is
     a declaration of the research record. For every face step that acts on all alternatives alike with a word phase
     affine in the word the same holds, on one cell and on the Level 1 route.
   - On one cell no assignment of fixed prices to matter records balances the half-sum of squared seam readings at the
     three incident words (changes 17/2, 7/2 and −3/2). The same follows on any chart whose incident circulation can
     change while the matter records stay the same.
   - With the phase exp(−i g (h/2)|E|²), g > 0, on the flux sectors, the electric term of a lattice gauge theory, the
     same registered readers respond while every sharp record is unchanged. That phase is a declaration outside the
     specification. The full declared coupled action evaluated on the registered words gives the delayed crossing
     −h q²/2, with no dependence on the seam value.

   One ledger for matter and field is **open**.
9. **Quanta and positronium.** A photon count needs quantized field modes (PR-188) and a propagating field with two
   helicities (PR-53); a bound conjugate pair needs spin and an exchange sign (PR-47, PR-95, rows 06 and 07). J reverses
   (E, B) and commutes with the free update ([native channel](../row_08/NATIVE_CHANNEL.md), **measured**). **Open.** Once
   these hold: **standard**, a pair with orbital L and spin S has charge parity (−1)^(L+S) and n quanta have (−1)^n, so
   para goes to even and ortho to odd counts, and two quanta are forbidden for spin one (Landau and Yang; Berestetskii,
   Lifshitz and Pitaevskii, Quantum Electrodynamics).

## The premises

| Premise | Register and status | First exact tests |
| --- | --- | --- |
| Conjugation of the weak defect on its reference | PR-178, Partial; pc-e, Partial | Not tested |
| The field acts on charged matter | PR-161, Open; PR-54, Partial | [Seam field on matter](../premises/seam_field_on_matter/README.md): stopped under word phases affine in the word; a declared electric word phase makes the readers respond |
| A field energy exists | PR-66, Demonstrated | Used in links 5 and 6 |
| Field quanta and a photon mode | PR-188, Open; PR-53, Open | Not tested |
| Bound pair with spin and exchange sign | PR-47, Open; PR-95, Open | Not tested |
| Energy per unit of load | Cancels here (link 7) | [Free body](../premises/free_body/README.md): free in every native record |

Row register `ow-08-antimatter-annihilation` ([register](../../../../../docs/registers/OBSERVABLES.json)) is Partial
across laws.

## The experiment

**Declared electric word phase, then the ledger (discharges the hypothesis of link 8: matter alternatives carry the
weight of the field).**

- Step 1 is a declaration and no run: one sentence that fixes the amplitude of a sharp word under the face step,
  written independently of these rows. The candidate is exp(−i g (h/2)|E|²) with g > 0. It is a declared extension
  with its own construction and evidence; every run implements one extension, so no run replaces it.
- Step 2, the coefficient. On one face-free seam, two strict births on commissioned coherent copies with a second
  booked birth on the same seam and n face steps between them. Observers: the X readers of each pair at the two ends.
  The two births agree with probability 3/4 at unit weight and 1/2 + cos(g n h (3F + 9/2))/4 under the declared phase,
  F the seam value; two waits decide g, with no control bit. A delayed crossing of one seam at two seam values, with
  one control bit, gives the same decision.
- Controls that can fail: a planted link phase down to 2⁻²⁰ of a turn must be resolved; a planted gradient phase must
  leave the readers unchanged; a sharp reading of the seam between the two births must return 1/2.
- Step 3, the ledger. Under the declared phase, solve α ΔM + w(collar) + ΔU_field = 0 over k ∈ {−1, 0, +1} and all four
  strict terms on the rank-49 aperture (16 edges, 3 faces), with one of the eight zero-curl sources of the
  [contact survey](../row_08/CONTACT_SURVEY.md) as the control that must admit a solution.
- Where and size: exact arithmetic on one seam and one cell in seconds, the Level 1 route in the
  [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider) in minutes.
- Without the declaration the clause reads as two separately calibrated readings on one event: the material work at
  the contact (63/2 exchange units) and the remote wave energy (35/408).
- Serves rows 05, 20, 21 and 31, which wait on the same weight.

The positronium follow-on waits on rows 06, 07 and 29 and has no experiment of its own.

## The challenge

A reading of the row takes "convert" as two things that turn into a third kind of stuff. In quantum electrodynamics
nothing converts either. Matter and field exchange energy through the term E·J of one coupled Hamiltonian, and
"annihilation" names that bookkeeping on one event. Read in records, the row asks that two conjugate charge readings
clear together and that the energy the matter meter loses equals the energy that receivers at a distance record.
"Photon" names a count taken by a number-resolving receiver, not an object leaving the source.

## Answer to OpenWave

The row asks that a particle and its conjugate turn into radiation, with the two- and three-photon positronium channels
as follow-up. On the Reciprocal Seam law two conjugate weak charge readings clear together in one ordinary contact
with probability 1/2 (161 of 302 contacts on complete spheres, 20 of 37 on a Level 202 camera), and an observer that
shares neither endpoint recovers the outgoing field energy 35/408 from seven of its own readings. Gauss's law of the
seams and the field-energy balance of a hopping current are proved. With the registered material operations the matter
records are the same for every sharp incident field, so one energy ledger for matter and field is not yet shown; it
needs a declared field weight on matter alternatives, such as the electric term of a lattice gauge theory. Photon
counts and positronium wait on field quanta and a bound pair with spin, both not yet shown.
