# Row 08 · Antimatter and annihilation

[Can a finite reference hide a charge transfer?](../experiments/charge_identifiability/README.md) Two independent neutral changes of inventory could separate the competing additive charge assignments. The tested material operations supply neither. For a success that consumes one count bin from a finite bank, a returned bank has a detectable change even if only successful runs count. With three bins and half the trials successful, the change is at least 1/6 in probability. Count or independently calibrate the reference before inferring charge.

In observer 0’s first 13 local versions on Level 202, all 194 first load reports carried the origin’s initial reading. At 19 origins, repair changed the reading on the material cut. The version orders first arrivals for observer 0. [What does the first load report date?](../experiments/native_record_provenance/README.md)

Observer 10 sent its negatively charged stock to 13 and received it back. The two exchanges restored the stock and its longitudinal field. Waiting four field records deposited 0.24305–0.24932 work units, and waiting seven deposited 0.10297–0.10924. The field calorimeter agreed with both local work readings. [Where does the energy go when the charge returns?](../row_02/closed_field_work/README.md)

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
   [`sec:rs-pair`, particle fragment L99](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L100):
   the strict write has terms of amplitude +1/2 and −1/2. Gives clearing with probability 1/2. **Measured**: 161 of 302
   strict contacts on four complete spheres and 20 of 37 on the Level 202 radius-24 camera
   ([contact survey](../row_08/CONTACT_SURVEY.md)).
3. **The moved unit is a field record.**
   [`prop:rs-gauss`, fragment L251](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L334);
   Lean [`ReciprocalSeam.SeamField.preserves_budget`](../row_01/seam_field/SeamField.lean#L8). Hypotheses: strict and
   quiet repairs, booked exchanges, source-free face steps. Gives one unit of current on the contact seam. **Proved.**
4. **Field evolution.** Face chart, curl-free initial field and step h = 1/3 ([specification](../../SPEC.md#electric-seams);
   [fragment L463-471](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L463)). The
   registered face step is an update of numbers on the sharp seam and face values. **Declared.** On the complete small
   spheres the [declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres) merges
   faces across every gateway that is no seam, as each owner's Gauss comparison requires, with the pentagon weight and
   h = 1/3 declared; there the step is reversible, keeps every owner's charge reading and a quadratic form exactly, and
   is stable ([field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_field)).
   On the 54 charts of the native field cohort the identities 18A − 2CᵀC = TᵀT and DC = 0 hold exactly, and 250
   forward and 250 inverse steps keep the conserved form to a relative drift below 3 × 10⁻¹⁵
   ([E18](https://ldc.floatingpragma.ai/evidence.html#E18)); 48 paired pulse tests on Levels 1, 3 and 4 read the
   predicted signed response at the receiving seam ([E20](https://ldc.floatingpragma.ai/evidence.html#E20)).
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
   [`thm:rs-mass-identifiability`, fragment L451](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L626)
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
     same registered readers respond while every sharp record is unchanged. The specification fixes no such phase. The
     full declared coupled action evaluated on the registered words gives the delayed crossing −h q²/2, with no
     dependence on the seam value.
   - On the declared construction the phase follows from two stated premises. The field is quantized with the step's
     own bracket and one action unit κ, so the step has one implementer up to a phase in each charge sector (Stone and
     von Neumann on the finite sphere). A product of seam-local electric factors that implements the step has the form
     exp(−i(h/κ)(E_s²/2 + a_s E_s)) with Cᵀa = 0 on every seam that borders a face, and leaves the factor free on a
     bridge seam, whose row of C is zero; the locality assumption a = 0, bridges included, gives exp(−i(h/κ)E_s²/2),
     that is g = 1/κ. κ is declared (18 where a number is printed), and the coupling of the charge unit is 9/κ. Under
     it the field weights matter alternatives
     ([pair field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)):
     two strict pairs A and B with words a and b carry the phase aΘ_A + bΘ_B + abχ, and χ(n)/n tends to
     (h/κ)⟨d_G^A, d_G^B⟩. The owner of pair A reads its phase reader at its own record count, the owner of pair B
     reads B's word, and the conditional phase between them is exactly zero until the field's cone joins their seams,
     χ(n) = 0 for n < r + 2 field steps with r the ring distance between the faces of the two seams; until then each
     marginal equals its value with the other pair absent, while correlations prepared in the vacuum may persist. The
     static cross term is (Dd_A)ᵀ(DDᵀ)⁺(Dd_B), and the finite model supplies no scattering. **Proved** on that
     construction, for static pairs; independent Fock controls agree with these formulas below 8 × 10⁻¹⁵
     ([E09](https://ldc.floatingpragma.ai/evidence.html#E09)).

   One ledger for matter and field is **open**: the matter meter of link 7 and the field's conserved form are not yet
   read on one energy scale.
9. **Quanta and positronium.** A photon count needs quantized field modes (PR-188) and a propagating field with two
   helicities (PR-53); a bound conjugate pair needs spin and an exchange sign (PR-47, PR-95, rows 06 and 07). On the
   declared construction the field's modes are quantized: its vacuum is the ground state of the conserved form and
   every mode carries bosonic quanta ([pair field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)).
   Light of that construction travels at c·tick = h√(3/2)Δ to leading order in every direction of a regular patch,
   and the field is a free wave sector with two spatial directions, where it has one transverse polarization, so a
   count of two helicities and the polarization correlation of two quanta are not available on that description.
   J reverses (E, B) and commutes with the free update ([native channel](../row_08/NATIVE_CHANNEL.md), **measured**). **Open.** Once
   these hold: **standard**, a pair with orbital L and spin S has charge parity (−1)^(L+S) and n quanta have (−1)^n, so
   para goes to even and ortho to odd counts, and two quanta are forbidden for spin one (Landau and Yang; Berestetskii,
   Lifshitz and Pitaevskii, Quantum Electrodynamics).

## The premises

| Premise | Register and status | First exact tests |
| --- | --- | --- |
| Conjugation of the weak defect on its reference | PR-178, Partial; pc-e, Partial | Not tested |
| The field acts on charged matter | PR-161, Open; PR-54, Partial | [Seam field on matter](../premises/seam_field_on_matter/README.md): stopped under word phases affine in the word; an electric word phase makes the readers respond. On the declared construction, with κ and the locality assumption, a strict pair is a static two-state source and the word of one pair changes the phase record of another, exactly zero before the field's cone joins them (link 8, [E09](https://ldc.floatingpragma.ai/evidence.html#E09)): discharged for static sources on that construction; a transported charge was not run |
| A field energy exists | PR-66, Demonstrated | Used in links 5 and 6 |
| Field quanta and a photon mode | PR-188, Open; PR-53, Open | On the declared construction: bosonic quanta on the vacuum of the conserved form; a free wave sector with two spatial directions, the analytic speed h√(3/2)Δ per tick to leading order in every direction of a regular patch and one transverse polarization (link 9) |
| Bound pair with spin and exchange sign | PR-47, Open; PR-95, Open | Not tested |
| Energy per unit of load | Cancels here (link 7) | [Free body](../premises/free_body/README.md): free in every native record |

Row register `ow-08-antimatter-annihilation` ([register](../../../../../docs/registers/OBSERVABLES.json)) is Partial
across laws.

## The experiment

**Electric word phase, then the ledger (discharges the hypothesis of link 8: matter alternatives carry the weight of
the field).**

- Step 1, the phase: supplied on the declared construction by the quantization with κ and the locality premise of the
  electric factor, with g = 1/κ on every seam between two faces (link 8). The specification fixes no phase for a
  superposed word and the registered code updates sharp numbers, so the step holds on that construction.
- Step 2, the coefficient. Two strict births on one seam, on commissioned coherent copies with a second booked birth
  and n field steps between them. Observers: the X readers of each pair at the two ends. On a face-free seam the two
  agree with probability 3/4 at unit weight and 1/2 + cos(g n h (3F + 9/2))/4 under the electric phase, F the seam
  value. On the declared construction g = 1/κ follows; its face-free seams are bridges, where the step leaves the
  factor free and the locality assumption fixes it, and on a seam between two faces the phase follows the reader law
  of the pair instrument, the Coulomb rate plus a bounded radiated part. κ is declared, so two waits return the declared κ and fix nothing independent until a reading outside
  the construction anchors κ.
- Controls that can fail: a planted link phase down to 2⁻²⁰ of a turn must be resolved; a planted gradient phase must
  leave the readers unchanged; a sharp reading of the seam between the two births must return 1/2.
- Step 3, the ledger. On the declared construction the field side is the change of the conserved form, which every
  step keeps exactly. A birth displaces the field by one charge unit on its seam; of the displacement's squared norm 9
  the static Coulomb part is ‖d_G‖² = 9R_eff, with R_eff the resistance across the seam, and the radiated part is
  9(1 − R_eff); on a bridge R_eff = 1, so the pair there radiates nothing and keeps V = 1. A booked exchange of the
  pair's words between birth and reading reverses the displacement: the Coulomb part of the pair's phase runs backwards, returns to zero when the wait after the exchange
  equals the wait before it, and the field radiates a second time (a theorem of the pair instrument, checked by brute
  force and not tabulated on the spheres). Solve α ΔM + w(collar) + ΔU_field = 0 over k ∈ {−1, 0, +1} and all four
  strict terms on the rank-49 aperture (16 edges, 3 faces), with one of the eight zero-curl sources of the [contact
  survey](../row_08/CONTACT_SURVEY.md) as the control that must admit a solution. Not yet run.
- Where and size: exact arithmetic on one seam and one cell in seconds, the Level 1 route in the
  [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider) in minutes.
- Until the ledger is solved the clause reads as two separately calibrated readings on one event: the material work at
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
records are the same for every sharp incident field. On the declared construction, which quantizes the field with the
step's own bracket and one action unit κ, the field's electric term weights matter alternatives: the word of one strict
pair changes the phase record of another, exactly zero until the field's cone joins them. One energy ledger of the
matter meter and the field's conserved form is not yet shown. The field there has bosonic quanta and two spatial
directions, in which it has one polarization, so the remaining links are photon counts with two polarizations, which
need a field in three directions, and positronium, which also needs a bound pair with spin.
