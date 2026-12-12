# Row 24 · Muon decay

Fifteen ordered chains occur among 426 strict formations in the camera. Eleven groupings across three paths give the proposed charged and neutral balances. Every grouping admits an earlier neutral spectator and a charged single already present after the first contact. The tested tag transfer requires a booking. No muon lifetime follows from the contact order. [Decay controls](../../particles/standard_model/charged_lepton_comparison/weak_reactions/README.md) · [Tracking and handoffs](../../particles/standard_model/charged_lepton_comparison/defect_histories/README.md)

A finite implication identifies the order of a two-step charged-current decay among at most three independently qualified carrier classes. The observed isolated native birth supplies one negative single and one neutral. A tagged heavy-parent cascade is open. [Observer tests and identification theorem](../../particles/standard_model/charged_lepton_comparison/composite_doublets/README.md) · [Formation, recoil and clock](../../particles/standard_model/charged_lepton_comparison/three_measurements/README.md)

Observers 5 and 7 recorded three beat rates on the same transported neutral stock with equally shaped receiver openings. The first receiver predicted all three held returns at the second. Observer 4 used openings of a different shape and resolved only two rates. [Do three particle lines travel with the particle?](../row_10/family_clock/README.md)

**Well-posed on observer records.** Official requirement ([OW-24](../../../../evaluation/openwave_criteria.json)):
"Observe an identified muon decay into an electron with neutral products." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`. Related records:
[row 9](../row_09/README.md), [row programme](../ROW_PROGRAM.md).

## The observation

Physicists stop muons in a target and time them. A scintillator records a start signal when a muon stops and a stop
signal when an electron leaves; the histogram of delays is exponential with a mean of 2.197 µs (Rossi and Hall timed the
same decay in flight to read time dilation; MuLan at PSI measures the mean to parts per million). The muon is identified
before it decays by its momentum and range or by the pion decay that made it. The electron's energy spectrum is
continuous up to about 52.8 MeV (the Michel spectrum), so two invisible neutral products carry the rest, and no search
finds μ → eγ, so the two neutrals carry different lepton flavours.

The same observation in an OPH universe has these records:

- **Herald.** An owner H records a charged excitation in the muon rate class (the family record of rows 10 and 11) and
  starts its own calibrated clock at that record.
- **Products.** Later, receivers record a charged stock in the electron rate class and two neutral arrivals, each
  joined to H's herald by booking receipts; H records that the heralded record is gone.
- **Lifetime.** The distribution of H's clock readings between herald and disappearance, compared on matched
  preparations. A journal version or a scheduler step is no duration until linked to H's calibrated clock.
- **Energy.** One dictionary for the parent and the three products, on the ledger of rows 08 and 09.

On the tested law a native conversion with a charged parent, a charged product and a neutral product is on record: on
the complete Level 2 sphere (320 observers, manifest SHA-256
`1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`) the endpoint owners of every strict formation record
a charge −e double (load two) beside a vacancy turning into a −e single and a neutral single, 20 of 20.

## The chain

1. **The herald's clock.** [Cell clock, flagship L1406](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1496):
   the clock (5 − √5)/2 is read on Levels 10, 13 and 202, and the Level 10 rate predicts all 32 held-out Level 202 click
   counts. **Measured.** Lean
   [`OPH.D1Time.TwoSharedEventComparison.calibration_unique`](../../../../../Lean/Time/ClockComparison.lean#L106): two
   shared events fix the map between two observers' clocks. **Proved.** Journal versions carry no duration
   ([flagship L1437](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1527)).
2. **First open link: an identified muon.** A charge −1 colour-singlet branch in a rate class distinct from the
   electron's, confirmed at a receiver: [row 11](row_11.md), link 4. The papers' family band and its conditional
   selection are proved
   ([`prop:band-selection`, gauge paper L1261](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1537);
   [`family_band_selected`](../../../../../Lean/Screen/A5FamilyBand.lean#L378)); the
   [exact test of the family-label premise](../premises/family_label/README.md) finds the band carried whole by the
   registered whole-stock route with one rate. **Open.**
3. **A native charged-to-charged-plus-neutral conversion.** The same exact test: the home-load reader separates a charge
   −e double (load two) from a charge −e single (load one), and the strict write converts the double into a −e single and
   a neutral single.
   [`sec:rs-pair`, fragment L99](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L100);
   20 of 20 on Level 2 ([flux daughter](../row_09/FLUX_DAUGHTER.md)). **Measured.** On the Level 2 archive of 320
   cells the sharp charge camera reads every owner's charge change as the sum of its outward link changes; at 12 of the
   20 repaired gateways the former double records +e and its peer −e, and at the other 8 both ends record zero
   ([evidence entry E22](https://ldc.floatingpragma.ai/evidence.html#E22)). The double carries the internal
   numbers of the weak singlet ([Standard Model candidates, line 12](../../particles/standard_model/README.md)), so this
   conversion changes the weak representation and needs a vacancy partner; whether the double is a heavier charged
   lepton is not yet shown, and it needs rest-energy and decay records.
4. **One neutral per charged product on ordinary operations.** Lean
   [`ReciprocalSeam.NeutralRelease.primary_sum`](../row_09/NeutralRelease.lean#L31) holds for every ε; at ε = 0 and
   ε = 1 it gives conservation of D = n_lower + n_double and U = n_upper + n_double on every primary branch, and
   [`exchange_sum`](../row_09/NeutralRelease.lean#L41) on every exchange. Hence along every history of ordinary
   operations new upper stocks and new lower stocks appear in equal numbers. **Proved.** A charged product with two
   neutral products therefore needs a neutral outside the stock counts (a field excitation) or an operation outside the
   ordinary set (a driven weak turn, which exchanges a whole unit with the apparatus, [row programme, line 9](../ROW_PROGRAM.md)).
5. **A free decay of the heralded branch.** [`Primary`](../row_09/NeutralRelease.lean#L13) returns every input other
   than a double with a vacancy unchanged, so on ordinary operations a lower single keeps its label. **Proved.** A native
   undriven charged-current transition between rate classes: **open** (nearest register PR-54).
6. **Two distinct neutral flavours.** [Row 10](row_10.md), links 4 to 7. **Open.**
7. **Energy accounting.** The ledger of [row 8](row_08.md) (link 8) and the neutral's energy of [row 9](row_09.md)
   (link 6). **Open.**
8. **The effective description.** **Standard**: a left-handed four-fermion charged-current interaction gives the decay
   μ⁻ → e⁻ ν̄_e ν_μ, the Michel spectrum and a lifetime proportional to the inverse fifth power of the parent's rest
   energy (Commins and Bucksbaum, Weak Interactions of Leptons and Quarks).

## The premises

| Premise | Register and status | First exact tests |
| --- | --- | --- |
| A second charged branch with its own family record | pc-mu, Partial; PR-36, Partial | [Family label](../premises/family_label/README.md): muon decay was not tested; not yet shown |
| A charged-current transition on the law's own operations | PR-54, Partial | Not tested |
| Light neutral products | `ow-09-neutrinos`, Partial | [Free body](../premises/free_body/README.md): lightness not yet shown |
| Two neutral flavours | pc-nue, pc-numu, Partial | [Row 10](row_10.md) |
| A calibrated clock at the herald | PR-160, Partial | Cell clock read on three levels |
| The row | `ow-24-muon-decay`, Partial across laws; its summary quotes Mamenas–Visser readings | On this law not yet shown |

Register: [observables](../../../../../docs/registers/OBSERVABLES.json).

## The experiment

**Step 0, exact (states link 4 as a Lean lemma).** Add beside [`NeutralRelease.lean`](../row_09/NeutralRelease.lean) the
lemma that `Primary` and exchange give Δn_upper = Δn_lower = −Δn_double with colour counts fixed, as the ε = 0 and
ε = 1 cases of `primary_sum`. The control that can fail: the 49 ordered input columns of the research kernel and of the
collider kernel ([`src/electric.rs`](https://github.com/muellerberndt/large-defect-collider/blob/main/src/electric.rs)),
where one counterexample column refutes it. Minutes.

**Step 1: the family-rate test of the [row 10 solution](row_10.md)** (Stages A and B, shared with rows 10, 11 and 18).
Only a positive result there continues.

**Step 2, conditional (discharges link 5).**

- Preparation: the complete Level 2 sphere, then a Level 202 slice, with a heralded branch of the heavier rate class at
  a named owner and every booking stopped except the ordinary schedule.
- Observers: herald H reads the rate class and its clock; receiver R_e reads charge −1 and the electron rate class; R₁
  and R₂ read neutral arrivals; H records the disappearance of the heralded record.
- Joint records: receipts tie the four records to one event; the survival fraction against H's clock, with every
  censored trial and every refusal counted; the energy balance on the dictionary of row 02.
- Controls that can fail: parent absent with injected daughters; the electron-class branch alone under the same
  schedule; a changed law with the conversion term between rate classes removed, keeping alphabet, routing and symmetry.
- Where and size: native electric kernel of the [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider);
  four observers; exposures out to the survival tail.

## The challenge

A reading of the row takes "muon decay" as a heavy thing that falls apart and carries its own clock. In quantum field
theory the muon contains no electron; the decay is a transition of one field excitation into others through the weak
current, and the lifetime is a distribution of clock readings at the laboratory, not a clock inside the muon. OPH reads
the same: the herald's clock readings between its record and the receivers' product records, joined by receipts.
"Identified" means a family record read before the decay, the open premise shared with rows 10 and 11.

## Answer to OpenWave

The row asks for an identified muon that decays into an electron with neutral products. In an OPH universe this is a
herald's record of a charged excitation in the muon family class, its clock readings until that record disappears, and
receivers' records of an electron-class charge and two neutrals joined to it. On the Reciprocal Seam law the herald
clock is measured on three levels, and a native conversion of a −e double beside a vacancy into a −e single and a
neutral is measured at every strict birth. On ordinary operations each such conversion makes exactly one neutral per
charged product (proved). An identified muon, its free decay and the two neutral flavours are not yet shown; the
family-rate test shared with rows 10 and 11 comes first.
