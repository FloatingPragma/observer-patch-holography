# Row 23 · Running coupling

**Well-posed on observer records.** Official requirement ([OW-23](../../../../evaluation/openwave_criteria.json)):
"Resolve a coupling that changes with measurement scale, including the onset near the physical core radius."
[All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`. The official criteria hold
no Reciprocal Seam result for OW-23. The [exact test of the colour-endpoint premise](../premises/fractional_endpoints/README.md)
read no coupling.

Exactly three settled colour tags give 82, 55 and 12 admitted collars at 7, 12 and 19 owners on the complete Level 2 shot zero. Neither tested colour-sector weight yields a common heat parameter at any size. No centre retains the same triple at both extreme sizes. A calibrated running coupling remains open. [Measured comparisons and controls](../experiments/tagged_profiles/README.md)

## The observation

Electromagnetism: the fine-structure constant read at zero momentum transfer (electron g − 2, atom-recoil
interferometry) is about 1/137.036; read from Bhabha and muon-pair cross sections at the Z pole it is about 1/128
(1/α_em(m_Z) = 127.95,
[gauge paper L1137-1139](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1137)).
The strong coupling read from hadronic τ decays near 1.8 GeV, from scaling violations in deep inelastic scattering,
from event shapes and the hadronic Z width at 91 GeV, and from jets at TeV energies falls with the momentum transfer;
the world average is α_s(m_Z) = 0.1180(9) (same lines). The instruments are luminosity monitors, calorimeters and
spectrometers; the probe scale is the momentum transfer Q, the inverse of the resolution.

In an OPH universe: an observer prepares a probe at a resolution it calibrates on its own records (a collar of owners
whose area it reads from an owner count and a calibrated cell area, or a wave vector read as a phase across ranged
ports). It reads a dimensionless ratio of records: colour-sector frequencies on the collar, or a count relative to a
fixed-coupling control. It compares the ratio at two resolutions and predicts a third, held out. The row asks that the
ratios differ beyond geometric dilution, form factor and instrument bandwidth.

## The chain

1. **proved** Finite matter image,
   [flagship `thm:matter-image`, L2042-2062](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2042);
   Lean [`selection_unique`](../../../../../Lean/Screen/ExteriorSelection.lean#L101). Gives the representation content
   of one generation. On the law the module is **declared** ([row 12](row_12.md), link 1).
2. **open** Family count: PR-36 (Partial), gauge paper
   [`prop:generation-window`, L1238](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1238)
   and [`prop:band-selection`, L1261](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1261).
   The sign in link 3 needs at most eight families, not exactly three.
3. **standard** One-loop slopes from the representation indices: Lean
   [`representation_indices`](../../../../../Lean/Screen/RGRepresentationFrontier.lean#L46) (per-copy indices 2, 2,
   10/3), [`declared_three_one_evaluation`](../../../../../Lean/Screen/RGRepresentationFrontier.lean#L76) (b_Y = 41/6,
   b₂ = −19/6, b₃ = −7 at three families and one Higgs doublet),
   [`family_copy_shift`](../../../../../Lean/Screen/RGRepresentationFrontier.lean#L83) (each copy adds 4/3 to b₃). The
   one-loop formula is imported, as the file header states. b₃ < 0: asymptotic freedom (Gross and Wilczek, Politzer,
   1973). b_Y > 0: the electric coupling grows at short distance by vacuum polarization (Uehling 1935).
4. **declared** The coupling chain of the gauge paper
   ([L1133-1154](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1133)):
   from 1/α_U = 24.3166 at M_U = 2.4736 × 10¹⁶ GeV with slopes (33/5, 1, −3) it gives α_s(m_Z) = 0.11834,
   sin²θ_W(m_Z) = 0.23074 and 1/α_em(m_Z) = 128.31 against the measured 0.1180(9), 0.23122 and 127.95. The hypercharge
   slope, the factor P^{2/3} in M_U and the collar weights are declared, and "the chain is not derived". Register PR-37
   (Open).
5. **proved** Edge-sector law,
   [gauge paper `thm:edge-sector-law`, L1502-1513](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1502):
   on a collar the sector frequencies are p_R = d_R e^{−tλ_R}/Z. With the two-dimensional Yang-Mills identification
   t = g²A/2, an observer reads g²_ent = 2t/A from frequencies on a collar of area A. The Casimir log-gap ratios
   Δ₈/Δ₃ = 9/4 and Δ₆/Δ₃ = 5/2 are parameter-free checks
   ([L1549-1563](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1549)).
   Hypotheses: A1-A3, the fixed-cutoff overlap-gauge realization, a quasi-local local-Gibbs generator, EH-1 (the edge
   generator is the group Laplacian, a declared input) and EH-2 (the one-sided algebra). The S₃ plaquette
   counterexample
   ([L1568-1584](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1568))
   shows that gauge symmetry alone does not give EH-1. No Lean module.
6. **open (first open link)** One interaction of the law whose strength observers read at two calibrated scales.
   What the law's records give: (a) the charge read on a closed cut equals the enclosed charge on every contour
   ([`isolated_endpoint`](../row_12/StringEndpoint.lean#L55)), and no tested transition changes matter amplitudes with
   the incoming field (PR-161 Open), so no polarization dressing enters the electric records; (b) the colour contrast of
   the material meter is 3/4 at one contact and exactly zero at two to seven contacts
   ([colour string tests](../row_12/colour_string_tests/README.md)), a form factor with onset at one contact; (c)
   native unselected colour pairs give antisymmetric weight 0.3304 [0.30525, 0.35556]
   ([row 12, L52](../row_12/README.md)), the multiplicity value 1/3 within its interval. Read through link 5 this is t
   between −0.065 and +0.049 at one-contact scale, a diagnostic only, since EH-1 is not yet shown on the law. No registered
   link record depends on colour; whether a colour coupling on this law, such as the material meter's contact exchange
   or the edge-sector coupling, changes with probe scale is not yet shown.
7. **open** Scale calibration: a collar area from owner count times the calibrated cell area (PR-17 Open), or a
   momentum from phase across ranged ports (PR-160 Partial; the ruler of rows 20 and 29).
8. **standard** With links 5 to 7 on one interaction, the one-loop law of link 3 predicts the coupling at a held third
   scale from the first two.

## The premises

- EH-1 and EH-2 of `thm:edge-sector-law` on the law's collars: not yet shown. Register
  ([OBSERVABLES.json](../../../../../docs/registers/OBSERVABLES.json)) `asymptotic-freedom` (Open, [PR-54]);
  `alpha-s` (Open, [PR-14, PR-38, PR-39, PR-17, PR-37, PR-54, PR-15]).
- PR-54 (Partial): a gauge connection acting on the code. With colour links ([row 22](row_22.md), E22) a Wilson-loop
  coupling at two plaquette scales is a second route.
- PR-161 (Open): the seam field acts on charged matter, for any electric running by screening. The quantized field of
  the complete small spheres is one fixed linear step, and its static law between charges is one logarithmic Green
  function with a single coupling g over all separations (rms residual 0.045 at Level 4;
  [pair field](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/pair_field)). The linear
  field alone gives a scale-independent electric coupling; an electric running needs matter that the field acts on.
- PR-37 (Open): conventions of the one-loop chain. PR-36 (Partial): family band.
- PR-17, PR-15 (Open, calibration): area and energy anchors for the probe scale. For a momentum read as phase across
  ranged ports, observer 0 on the complete small spheres reads ranges from light arrivals on its own seams, with a
  held-out median error of 1.4% on the fully enrolled Level 4 sphere and 7.9% on the registered one
  ([light](https://github.com/muellerberndt/large-defect-collider/tree/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_light);
  [declared construction](../experiments/README.md#five-instruments-on-the-complete-small-spheres)). These ranges are
  in light units of its own ticks and fix no physical length anchor.

## The experiment

**E23, links 5 to 7: the edge-sector coupling on collars of three sizes.** Preparation: the complete Level 2 sphere of
the release (manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`), settled by ordinary
service. Collars fixed before any colour read: scale A one contact (two owners sharing a seam), scale B a home and its
ring (seven owners), scale C nineteen owners, held out. Each collar's area is its owner count times the calibrated cell
area, recorded first. Observers: the collar owners; a reader of total colour (singlet, octet, decuplet frequencies,
[colour binding](../../particles/COLOUR_BINDING.md)) on fresh copies. Readings: p_R per collar. Comparisons: the
log-gap ratio Δ₈/Δ₃ against 9/4 (tests EH-1); t and g²_ent = 2t/A at A and B; the prediction for C. This original singlet–fundamental comparison requires a preparation admitting both trialities. Three fundamental stocks instead admit singlet, octet and decuplet sectors. The revised test linked above checks their Casimir gaps before estimating a coupling. Controls that can fail: a
planted Gibbs preparation of known t, for which the reader must return t and its area dependence; the electric
enclosed-charge reading on the same collars, which must stay fixed; a changed law with a colour-weighting step at booked
contacts, which must change t. Second arm: with the planted colour link of E22(b), read the Wilson-loop coupling at two
plaquette sizes. Where and size: a reader in the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider) (`science/electric_catalogue/`) and a
new row 23 folder beside the [row programme](../ROW_PROGRAM.md); seconds of computation, one owner, one to two days.
Discharges EH-1 on the law's records or stops this route on its stated domain. Serves rows 22 and 23.

## The challenge

A reading of the row takes the "physical core radius" as the radius of a particle core at which the coupling starts to
change. The solution does not adopt that reading, and ordinary quantum field theory sets the onset otherwise. The
electric charge read at distance r departs from its long-range value below the reduced Compton wavelength of the
electron, about 386 fm, because pairs of the lightest charged particle polarize; the electron itself shows no size down
to about 10⁻¹⁸ m. The strong coupling changes logarithmically at every scale and becomes large near 1 fm, a property of
the running and not of a core. In OPH a coupling is a ratio of records read at a resolution the observers calibrate, a
collar area or a momentum, and the scale at which it changes is set by which sectors those records resolve.

## Answer to OpenWave

The row asks for a coupling that changes with probe scale and starts to change at a core radius. In an OPH universe an
observer reads a coupling as a ratio of records, such as colour-sector frequencies on a collar of calibrated area, and
compares it at two resolutions. Proved: the edge-sector law that turns such frequencies into a coupling, under its
declared hypotheses. Standard, with the one-loop formula imported: the slopes of the matter content, whose negative
colour slope is asymptotic freedom. Declared: the paper's coupling chain, which gives α_s(m_Z) = 0.11834 against
0.1180(9). Not yet shown on Reciprocal Seam: a coupling read at two calibrated scales; its native colour pairs sit at
the multiplicity value, and its electric charge on closed cuts equals the enclosed charge at every size. A reading of
the row places the onset at the radius of a particle core. The solution does not adopt it: in ordinary field theory the
onset is set by the lightest charged pair.
