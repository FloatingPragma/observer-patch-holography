# Row 10 · Neutrino oscillations

[Independent precision check](../experiments/tag_precision/README.md) on the commissioned zero-winding work tags. A change of one binary64 spacing in a measured fraction can break the normalization test. At 60 and 90 decimal digits, the two readers agree. Of 108 recorded angle coordinates, 44 miss the original numerical tolerance. Each of the 36 assignments misses at least two physical angle intervals at both precisions. The family identity and range over energy are open.

On sixteen bridge paths, a joint reading of nine weak positions and their compensating records isolates exactly three directions at arrival and one free field record later. The three bridge works are 13, 14 and 14½. The neutral partners have the same values. Moving a pair changes the result. The matched neutral interval supplies no independent oscillation between the charged energy lines. [Full charged and neutral comparison](../../particles/standard_model/charged_lepton_comparison/nine_echo/README.md)

For a common closed set of exact weak doublets, a difference of a constant and single-position terms between partner energies forces one common shift. A charged eigenline then returns only to itself after a matched neutral wait. Two conditional neutral pulses give three nonzero outputs on the same detector. Their settings supply the mixing. [Partner-gap theorem and controls](../../particles/standard_model/charged_lepton_comparison/partner_gaps/README.md) · [Two detectors](../../particles/standard_model/charged_lepton_comparison/paired_currents/README.md)

Observers 5 and 7 recorded three beat rates on the same transported neutral stock with equally shaped receiver openings. The first receiver predicted all three held returns at the second. Observer 4 used openings of a different shape and resolved only two rates. [Do three particle lines travel with the particle?](../row_10/family_clock/README.md)

**Well-posed on observer records.** Official requirement ([OW-10](../../../../evaluation/openwave_criteria.json)):
"Distinguish three neutrino flavours through production and detection, observe their oscillations and extract the PMNS
angles." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`. Related records:
[row 9](../row_09/README.md), [flavour transport](../../particles/FLAVOUR_TRANSPORT.md).

## The observation

Physicists never see a neutrino change kind. They count charged leptons at a detector and compare the counts with the
charged lepton that accompanied production. Super-Kamiokande (1998) counted muon-like and electron-like Cherenkov rings
from atmospheric neutrinos and found fewer muon-like events from below, after a baseline of up to 13,000 km through the
Earth, than from above. SNO (2001) compared, on one heavy-water target, the charged-current rate (electron flavour
only) with the neutral-current rate (all flavours). KamLAND recorded the survival of reactor antineutrinos against L/E
with an oscillatory dip, and Daya Bay compared near and far detectors for the third angle. Every reading is a pair: the
charged lepton at production and the charged lepton at detection, with the distance and the energy.

The same observation in an OPH universe has these records:

- **Production.** A source owner S records a strict birth: a neutral half and a charged partner born together on one
  seam. S reads the family record α of the charged partner on its own clock, and the energy of the release.
- **Detection.** A far owner R records the neutral's arrival and a charged-current conversion (a weak turn that makes a
  charged stock from the arriving neutral), and reads the family record β of that charged stock on R's clock.
- **Range and energy.** S and R establish their range L by their own ranging comparison and E on S's calibrated clock.
- **Joint record.** S and R join α and β through the booking receipts. The compared quantity is the conditional
  frequency P(β | α; L, E) on matched preparations; oscillation is its dependence on L/E.

**The record that would carry the family label.** The papers select the rank-three band of the twelve-port cell as the
family band. On the tested law that band lives in a twelve-port spatial register of a stock, which the law supplies
only under a commissioned exposure (the matched spatial-clock cohort or the declared joined-cell channel); the primary
settlement has no port frame ([collider `ENGINE.md`, line 103](https://github.com/muellerberndt/large-defect-collider/blob/main/ENGINE.md)).
The label is therefore read by two records of the receiving owner: its port-address arrival record after the
whole-stock route, which says which band value arrived, and the beat that its own spatial clock reads on the arrived
stock against the uniform mode, which says which rate class it belongs to. A family is a rate class that recurs on
owners of different geometry.

## The chain

1. **A neutral product with a charged partner at one birth.** [Row 9](row_09.md), links 2 to 4. **Measured** (20 of 20
   on Level 2).
2. **Three as a selected band.** [`prop:band-selection`, gauge paper L1261](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1537);
   Lean [`OPH.A5FamilyBand.family_band_selected`](../../../../../Lean/Screen/A5FamilyBand.lean#L378),
   [`cost_order_strict`](../../../../../Lean/Screen/A5FamilyBand.lean#L359),
   [`band_kernels`](../../../../../Lean/Screen/A5FamilyBand.lean#L338). Hypotheses: one complete faithful band in the
   window 3 ≤ r ≤ 5 realizes the family carrier, and the lower seam cost selects. Gives the rank-three band of cost
   5 − √5. **Proved** (conditional).
   [`cor:declared-completion`, L1302](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1588):
   three generations enter with a declared attachment of this band to the matter packet.
3. **The family band is also the three directions of the cell.**
   [`OPH.PortGramRepairBand.selected_family_band_is_port_gram`](../../../../../Lean/Screen/PortGramRepairBand.lean#L125):
   the selected band is the port Gram band, which the flagship's
   [`thm:rank-three`, L1263](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1299) reads as the
   three directions of the cell and its [cell clock, L1406](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1496)
   as the clock band. The gauge paper's
   [`sec:carrier-rotations`, L453](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L568)
   keeps the spatial, family and colour roles distinct, and its family-feedback construction uses a gauge-trivial
   ancillary triplet. **Proved.** Attachment to propagating matter: PR-36 (Partial).
4. **First open link: records that separate the family role, with three distinct rates.** The
   [exact test of this premise](../premises/family_label/README.md) gives: on the declared twelve-port register one π
   contact moves only the mouth amplitude; under the registered whole-stock route (the 84-contact word,
   [current epoch, line 20](../../../../experiments/joined_seam/CURRENT_EPOCH.md)) with closed cells the band is
   conserved (commutant 88) and the receiver's address reader separates its three values (total variation 0.7236), at
   one rate (**measured**, exact). Not yet shown: a native schedule that performs this route on a settled single, a rate
   that separates the three values, and records that separate the family role from the role as the three directions of
   the cell. **Open.**
5. **How many rates a symmetric register gives.** Proposition "Real cyclic averaging forces a repeated eigenvalue"
   ([particle paper L350](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L356)): a real
   three-fold symmetric kernel gives at most two values. **Proved.** Diagnostic of the computation from the same exact
   test: the regular mouth triple {0, 2, 8} gives band levels 82.924459 and 83.852317 (twice); the irregular triples
   (0, 1, 2) and (0, 2, 3), carried by 24 of the 80 Level 1 owners, give three distinct levels 82.763932, 83.419257,
   84.949707. These are eigenvalues of a declared generator; no receiver clock reading was simulated.
6. **Flavour is a charged-current coincidence.**
   [`sec:flavor-labels`, particle paper L301](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L331):
   with a connected charged-current mixing graph, conserved additive labels give one common neutrino label and one
   common charged-lepton label, so flavour names come from the charged partner at each vertex. Lean
   [`OPH.ChargedCurrentDictionary.charged_selection_rule`](../../../../../Lean/Screen/ChargedCurrentDictionary.lean#L319):
   the charged coupling links exactly the two components of a doublet. **Proved.**
7. **Mixing needs two different bases.**
   [Gauge paper L1494-1496](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1494):
   the mismatch of two diagonalizers of one current gives the mixing matrix (stated for quarks; the lepton case is the
   same algebra). On the one-stock construction the exchange generator is [8D + (D − A)/2] ⊗ I₅, all five labels share
   one spectrum, and no internally generated oscillation occurs there ([flavour transport](../../particles/FLAVOUR_TRANSPORT.md)).
   **Measured** (finite obstruction on that construction).
8. **Range and energy on observers' instruments.** Lean
   [`OPH.D1Time.TwoSharedEventComparison.calibration_unique`](../../../../../Lean/Time/ClockComparison.lean#L106): two
   shared events fix the affine map between two clocks. **Proved.** The cell clock (5 − √5)/2 is read on Levels 10, 13
   and 202 (**measured**). A ruler that passes a flat-space test on the same events: PR-160 and PR-52 (Partial).
   **Open.**
9. **Oscillation formula.** **Standard**: P(α → β) = |Σᵢ U_βi U*_αi exp(−i mᵢ² c⁴ L/2ħcE)|² (Pontecorvo; Maki,
   Nakagawa and Sakata; Giunti and Kim, Fundamentals of Neutrino Physics). Two settings of L/E fix the three angles; a
   third is held out.

## The premises

| Premise | Register and status | First exact tests |
| --- | --- | --- |
| Neutral product of a decay | `ow-09-neutrinos`, Partial; [row 9](row_09.md) | [Free body](../premises/free_body/README.md): lightness not yet shown |
| Family band attached to moving matter | PR-36, Partial; three-generations, Partial | [Family label](../premises/family_label/README.md): conserved three-valued record under the whole-stock route, one rate |
| Family-labelled couplings with physical chirality | PR-50, Open | Not tested |
| Muon and tau flavour production and detection | pc-numu, pc-nutau, Partial | Not tested |
| One clock and ruler on the same events | PR-160, Partial; PR-52, Partial | Holds in part on the complete small spheres, with journal rulers as recorded, a declared clock of one tick per committed record and a declared schedule of one field step per comparison round; the declared field travels at h√(3/2)Δ per tick to leading order in every direction of a regular patch, and 48 paired pulse tests read its predicted signed response ([E20](https://ldc.floatingpragma.ai/evidence.html#E20)); the remaining link is the experiment that reads range and bearing with a stable angle estimator on the complete sphere |
| Mixing angles | neutrino-mixing, Open; `ow-10-neutrino-oscillations`, Open | Not tested |

Register: [observables](../../../../../docs/registers/OBSERVABLES.json). The pair readers of the common apparatus act on
the two-word code of a strict pair
([bay census](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/bay_census);
[declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres)). Reading a family
sector with them needs a proved extension of their code map to that sector, and three analyser axes or three spectral
bands alone identify no flavour: the family records with three transported rates of link 4 come first.

## The experiment

**Family-rate test, shared with rows 11, 18 and 24 (discharges the attachment hypothesis of `prop:band-selection`: the
band travels with the stock and separates three rate classes).**

- Stage A, whether the band travels. Level 202 fixture, component 4293383343 (registered tile `compact-cells.json.gz`
  SHA-256 `bca0618e3421bca9cf4e19c123055cd8093d0a016af34c217b33a622360aaf63`; radius-7,904 manifest SHA-256
  `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`). Source S = 1431127786 prepares its matched
  spatial hand in three orthogonal band modes. The registered terminal full exchange with its chart carries the stock to
  R = 1431127787, which records its port-address law before the return. One π contact predicts total variation 0; the
  whole-stock route predicts 0.7236.
- Stage B, three rates. On one irregular-mouth Level 1 owner (triple (0, 1, 2) or (0, 2, 3); manifest SHA-256
  `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`) R's spatial clock reads the beat of each arrived
  band value against the uniform mode. Repeat on a second owner of different geometry. Three beats that recur are three
  rate classes; beats that change with the owner's geometry are a geometry label.
- Controls that can fail: S applies a vertex-turn recharting before transport; a direction of the cell moves with the
  turn (`band_kernels`: the band action is faithful), a rate class does not. A planted spectator triplet must be read at
  R. A changed law with three-fold symmetric complex link phases must give three rates where the registered real
  generator gives two. The home-load reader must lose the band value (total variation 0).
- Stage C, this row only. With rate classes for both the charged and the neutral half, compute the commutator of the
  neutral propagation generator with the charged rate-class projectors. A zero commutator gives P(β | α; L) = δ_αβ at
  every L on that construction; a nonzero one predicts P at two ranges and holds out a third.
- Where and size: exact computations per owner in seconds; Stage A on the fixture of the
  [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider).

## The challenge

A reading of the row takes "three neutrino flavours" as three kinds of thing that turn into one another in flight.
Ordinary quantum field theory reads it otherwise: a flavour state is not a particle of definite mass, and flavour is
defined only by the charged lepton at the production and detection vertices. Oscillation is interference between mass
components over the observer's L and E. OPH keeps exactly this definition, as a coincidence of two observers'
charged-lepton records, and replaces the time of flight by the range and energy that the two observers read on their own
instruments.

## Answer to OpenWave

The row asks for three neutrino flavours told apart by production and detection, their oscillation and the PMNS
angles. In an OPH universe a flavour is the family record of the charged partner that the source observer reads at
production and the receiver reads at detection, and oscillation is the dependence of their conditional frequencies on
range over energy. On the Reciprocal Seam law a neutral product with a charged partner is measured at every strict
birth, and the papers select a three-fold band as the family band by a proved conditional theorem. Under the
registered whole-stock route that band arrives at a receiver as a conserved three-valued record, at one rate. Records
that separate its family role from its role as the three directions of the cell, three distinct rates, a mismatch
between charged and neutral bases and the angles are not yet shown; the shared family-rate test decides the first two.
