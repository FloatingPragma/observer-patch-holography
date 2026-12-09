# Einstein Branch: Theorem and Dependency Index

This index covers GitHub issue #578. The Lean modules mechanize exact finite
algebra and the composition *conditional on* the listed continuum,
asymptotic, and physical inputs. A synthetic inhabitant of the
Einstein-admissible tower exists (`Geometry/EinsteinBranchInhabitant.lean`,
`demoAdmissibleTower`), which proves the premise clauses jointly satisfiable;
no general tower is constructed from bare consensus records. The separately specified pressureless clock-pair material supplies exact clock and release predictions at the ordinary coupling. A separate finite source-order path
constructs an exact `1+3` algebraic carrier and an explicit order-faithful non-chain
control; it does not construct the tensor fields or continuum tower consumed
by the Einstein branch.

For an aligned radiation beam, one ordinary calibration fixes the tidal response on the observed domain if energy alone determines that response across preparations. The proof gives two routes: all positive Doppler factors, or a single factor of two throughout the admitted interval and a limiting weak-beam gain. A covariant material-reference countermodel agrees on the ordinary calibration but changes the held reading. On lotteries over three enrolled preparations, one explicit equal-energy comparison gives the exact worst-case response difference. These are conditional identifications for the specified readers. [Boost and weak-beam limits](../ObserverPatchHolography/EinsteinBranch/NullBeamResponse.lean) · [Three-preparation bound](../ObserverPatchHolography/EinsteinBranch/ThreePreparationResponse.lean) · [Observer measurement and controls](../../model/candidate_laws/reciprocal_seam/openwave/row_27/null_beam_response/README.md)

Toolchain: `leanprover/lean4:v4.29.1`, Mathlib `v4.29.1`. The CI build imports
`EinsteinBranch/AxiomAudit.lean`, which applies `assert_no_sorry` to every
public theorem and prints a per-theorem axiom report. The reports contain at
most Lean's standard extensionality/choice/quotient axioms (`propext`,
`Classical.choice`, `Quot.sound`).

The main gravity paper organizes its record-to-curvature argument as Theorems 2.1 and 2.2, Theorem 3.1 and Corollary 3.2, the spherical realization in Theorem 4.1, the active-source consequence in Proposition 5.1, the overlap response in Theorem 6.1, and the full-fringe clock test in Proposition 6.2. Its formal crosswalk states which geometric and source identifications have analytic proofs. `DarkSector.overlap_response_difference_bound` propagates the two source errors, and `DarkSector.inward_acceleration_of_extra_mass` checks the sign after the radial force law is established. [Gravity paper](../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)

## Theorem-to-paper map

Gravity Section 4.1 follows the same-service publication on the declared clock-pair material from the local clock through the two exterior instruments. `PublishedSourcePopulation.conditional_binomial` gives the binomial coincidence census of the ordinary posts. `connected_score` and `correlated_pull` give the modular reading and the inward acceleration due to an excess over independent pairing at the same two measured rates. On the seed-31 source the modular change (2/33) log(5/16) relative to the product source predicts an exterior mass-length increment of 1/66, which clock spacing and free release recover within 2.58×10⁻¹⁰. [Source population declarations](../ObserverPatchHolography/EinsteinBranch/PublishedSourcePopulation.lean)

In dark-sector Proposition 4.2, the spherical material is weighed from two single-post frequencies and one reference-match frequency. `SphericalDust.coincidence_from_reference_match` proves the inverse on every source lottery and `reference_match_mass_error` propagates the frequency errors. Corollary 4.3 uses the nonnegative four-word probabilities to bound the coincidence mass sharply. The declarations `feasible_coincidence_iff` and `minimum_coincidence_pull` convert two measured single frequencies into a lower bound on extra inward acceleration at the ordinary gain. On eight separately generated source tapes the shared readings and the ordinary gain predict the exterior clock and release mass lengths within 2.76×10⁻¹⁰ (gravity Section 4.1). [Spherical source declarations](../ObserverPatchHolography/EinsteinBranch/SphericalDust.lean)

The ratio of active mass per coincidence to active mass per ordinary post is observable from two mass lengths and the local counts. The spherical declaration `relative_active_mass` cancels the common coupling and mass unit. The independent [rest, kinetic and active mass experiments](../../code/matched_einstein_limit/record_masses/README.md) specify what each native guide or exterior observer can weigh. Dark-sector Proposition 6.1 uses `free_ruler_contrast_exclusion` to separate every positive rescaling of a distance shape from the full measured acoustic-distance ellipsoid. Its [abundance certificate](../../code/cosmology/curved_joint_budget/PROOF.md) excludes the equal-ticket ceiling under the stated density and expansion assumptions.

Gravity Appendix I bounds the conservation defect of a randomized waiting average of the frozen first-law observable and characterizes its unique least-change conserved completion. Its Proposition I.1 states a finite necessary test of one ordinary gain, checked by `NativeOverlapStress.common_gain_cross_bound`. The small-ball theorem consumes the stress and area on a proper region; conservation of an extended modular observable alone does not identify that stress. [Conserved completion and common-gain bound](../ObserverPatchHolography/EinsteinBranch/NativeOverlapStress.lean)

[NativeCommonGeometry](../ObserverPatchHolography/EinsteinBranch/NativeCommonGeometry.lean)
proves prediction by a calibrated inverse of complete clock records,
nonidentifiability on an invisible source direction, and propagation of finite
bin errors (gravity Theorem H.1 and Proposition H.2). The common source
description supplies no proper-metric, action-stress or physical
Newton-coupling identification.

Finite instrument tests accompany the quantified small-ball route. [RegionalMoments](../ObserverPatchHolography/EinsteinBranch/RegionalMoments.lean) bounds the leading stress estimate from the total mass of the weights, their absolute variation, stress oscillation and missed responses. [StationarityReadout](../ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) gives the exact fixed-volume determinant after an ordinary calibration and the finite-sum objective bound for separately surveyed regions at fixed total volume. The source must supply the independently measured forms on common proper balls, together with their uniform refinement bounds. [Native measurements](../../code/matched_einstein_limit/source_implication/README.md)

[NestedVolumes](../ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean) proves how entropy contrasts and independent shell-area and clock errors bound the change of radius at the same enclosed volume. The measured regions must be nested proper balls.

[GravityCalibration](../ObserverPatchHolography/EinsteinBranch/GravityCalibration.lean) proves how signed linear certificates bound the matter density, how nonnegative tracer mixtures bound the outer acceleration, and how a finite unit flow bounds cubic field energy. Its flat abundance theorem takes the measured matter lower bound and the stated baryon and neutrino caps as inputs. [TwoFrequencyClock](../ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) proves that two exact clock fringes with an irrational frequency ratio determine a common random elapsed time almost surely, given the same appointment and reference (gravity Proposition 6.2). On the twelve-port cell the gaps (5-√5)/2 and (5+√5)/2 of the one-stock generator L/2 have the irrational ratio (3+√5)/2. At finite precision an independent timing window is required to bound arbitrarily close recurrences.

| Lean declaration | Paper anchor | Level | What is proved / what is input |
|---|---|---|---|
| `BareConsensusTower` | `def:bare-finite-consensus-reduct` (`paper/reality_as_consensus_protocol.tex`) | exact finite structure | Finite states/quotients, mismatch, repair, normal forms, boundary data, and typed coarse maps. |
| `bare_consensus_not_einstein_complete` | `thm:bare-consensus-not-einstein-complete` (`paper/reality_as_consensus_protocol.tex`) | model-theoretic exact | Two free geometric decorations of the constant demo tower share one reduct and disagree on the integer Einstein identity. The quantifier ranges over free decorations; extensions whose geometry is read from `Quot` are the object of the readout and composition rows below. |
| `TypedArrowCommutation`, `ReadoutNaturality` | gravity Appendix A: (G1)–(G6) hold together on one source, state and refinement tower | explicit receipt predicates | Common-domain typed arrows and refinement diagrams are failable premises, not constructor truths. |
| `EinsteinAdmissibleTower` | gravity Appendix A, as the previous row | bundled conditional structure | Packages one bare source tower, its typed readouts, boundary fibre, arrow commutation, and refinement naturality; a synthetic inhabitant exists (`demoAdmissibleTower`), no source-derived inhabitant is constructed. |
| `boundary_fiber_readout_composition` | `thm:boundary-conditioned-uniqueness` (`paper/reality_as_consensus_protocol.tex`) for fibre uniqueness; the readout composition is Lean only | exact finite composition | Same protected boundary plus consistent fibre uniqueness gives identical geometry/modular/event/stress/entropy/scale readouts. |
| `tomographyDirections_null` | gravity Theorem E.1 (null tomography) | exact algebra | Each of the displayed nine directions is Minkowski-null. |
| `tomographyDecoder_design`, `tomographyDecoder_charge`, `tomographyCharge_injective` | gravity Theorem E.1 and its quantitative null reconstruction | exact algebra | An explicit left inverse for the nine-direction design map, hence exact rank-nine reconstruction of the trace-free symmetric tensor. |
| `null_cone_determines`, `jacobson_step` | gravity Theorems E.1 and E.2 | exact algebra | Null data leave exactly a metric multiple. |
| `directSumEntropy_eq_bulk_add_edge` | gravity condition (G4), the edge and centre convention (Section 1.1) | exact finite | Central-sector convention: Shannon entropy belongs to `S_bulk`; `S_edge = sum p log d`. |
| `centralVariation_eq_edgeEntropyVariation` | gravity Theorem D.1 (central term of `K_C=2pi B_C+Z_C`) | exact finite | `z_alpha = log d_alpha` makes the central variation exactly the edge variation. |
| `central_edge_normalization_defect` | Lean only | exact finite negative control | Computes the defect for a wrong central normalization. |
| `finite_bulk_edge_central_first_law` | gravity Theorem D.1 and the small-ball input of Appendix E | exact finite composition | Entropy differential = modular pairing, `K=2pi B+Z`, and `Z=L_edge` imply the boxed first law. These three equalities are explicit premises. |
| `maxEnt_envelope_identity` | gravity Appendix C, area, volume and the entropy variation | exact finite | Normalization tangent + unit constraint tangent + Gibbs differential imply `dS/dt=lambda`. MaxEnt-family existence is not asserted. |
| `diamondKernelIntegral_eq` | gravity Section 3.1 (`C_ell=4pi ell^4/15`) | exact coefficient conditional on kernel | Evaluates the radial polynomial integral as `4pi ell^4/15`; identification with a continuum modular charge is a premise. |
| `bulkSmallBallCoefficient` | gravity Section 3.1 and the small-ball input of Appendix E | exact arithmetic | Multiplies the kernel by `2pi` to obtain `8pi^2 ell^4/15`. |
| `fixedVolumeAreaCoefficient` | gravity Section 3.1 and the small-ball input of Appendix E | exact arithmetic | Checks the coefficient algebra; the smooth fixed-volume geometric expansion is not derived. |
| `restFrameEinsteinRelation` | gravity Corollary 3.2 and the small-ball input of Appendix E | exact conditional algebra | Stationarity + continuum kernel identity + fixed-volume area identity imply the rest-frame coefficient `8pi G`. |
| `unit_timelike_determines`, `tensor_upgrade` | gravity Theorem 3.1 (ten future unit timelike directions) | exact algebra | All future unit-timelike quadratic data determine every symmetric-tensor component. Coverage is a premise. |
| `ddiv_lam_eta`, `step_invariant_of_divergence_free` | gravity Corollary 3.2 and the quantitative null reconstruction of Appendix E | exact discrete composition | Ward+Bianchi divergence cancellation forces componentwise invariance of the metric residue. |
| `einstein_equation_with_constant_symm` | gravity Theorem E.2 | exact algebra conditional on conservation | Null metric ambiguity + Ward + Bianchi + symmetric connectivity gives one constant per component. Continuum conservation laws are premises. |
| `strictManifest_dependency` | Lean only | exact manifest logic | Every required finite/analytic/physical key has mathematical evidence. |
| `strictManifest_erase_required_fails` | Lean only | exact syntactic negative control | Erasing any required key fails strict validation. This does not claim semantic minimality. |
| `continuumEinstein_from_explicit_premises` | gravity Appendix A, the quantitative regional route to the Einstein equation; Theorem E.2 | conditional physical composition | Ward/Bianchi constancy is fixed by VR and the coupling is translated by the independent scale premise. |
| `composedEinsteinBranch` | Lean only; gravity Appendix A states the conditions it composes | composed conditional theorem | Returns the boundary/readout, first-law, MaxEnt, small-ball, common-tail, universal-source, dependency, and Einstein certificates from explicit premises. It proves no premise truth and no tower nonemptiness. |
| `composedEinsteinAdmissibleTower` | Lean only, as the previous row | bundled composed theorem | The same conditional implication with the finite/common-domain receipts supplied by an explicit `EinsteinAdmissibleTower` value. |
| `SourceDerivedSpacetime.sourceCarrier_one_three_signature` | finite source-carrier precursor | exact finite algebra | `ℝ × FrameQuotient` has real dimension four and an explicitly displayed `(+---)` Gram matrix. This is an algebraic carrier, not a manifold. |
| `Provenance.SemanticEventLog.generatedBeforeEq_isPartialOrder`, `finiteCausalSetAxioms` | finite source-causal order | exact finite order theory | Reflexive authenticated ancestry is a source-derived partial order, and every interval is finite at each finite cutoff. These are the abstract causal-set axioms, not a physical-causality or manifoldlikeness theorem. |
| `Provenance.SemanticEventLog.sourceHeight_eq_max_parentChainLength` | canonical source height | exact finite order theory | Source height bounds every authenticated-parent chain ending at an event and is attained by one such chain. It is an ordinal longest-chain coordinate, not a clock or proper time. |
| `Provenance.FiniteCausetCompiler.finiteStrictTransitiveRelation_realized` | finite-order grammar expressivity | exact abstract construction | Every supplied finite decidable strict partial order is exactly both parenthood and generated precedence of an abstract authenticated log, with rank derived from predecessor count. For a transitive input every strict-order pair is a `ParentEdge` rather than a Hasse-reduced edge; the snapshots are not proved to be one threaded execution and no physical order is selected. |
| `Provenance.FiniteCausetCompiler.finiteStrictTransitiveRelation_cover_realized` | finite cover-order grammar expressivity | exact abstract construction | Every supplied finite decidable strict partial order is realized by an abstract authenticated log whose direct `ParentEdge`s are exactly its Hasse covers and whose generated precedence is exactly the full order. The snapshots are not proved to be one threaded execution and no physical order is selected. |
| `SourceDerivedSpacetime.sourceCausalLE_isPartialOrder` | ambient Lorentz-cone order | exact finite algebra | The future-cone relation on the constructed `ℝ × FrameQuotient` target is a partial order. |
| `SourceDerivedSpacetime.EnumeratedCausalPlacement.finiteLog_has_separated_forwardCausalPlacement` | universal finite one-way placement | exact finite construction | Every finite authenticated log has an enumeration-dependent injective placement that sends generated ancestry into the source future cone and makes distinct equal-height events spacelike. The placement uses one spatial axis, is not source-selected, and need not reflect order. |
| `SourceDerivedSpacetime.RankSpatialCausalPlacement.generatedBefore_sourceCausalLE` | finite source-order precursor | exact conditional finite theorem | The ambient target is independently `ℝ × FrameQuotient`. Positive `timeScale` times canonical source height gives only the temporal coordinate of the supplied event placement, not a physical event time. A supplied spatial readback and authenticated-edge speed bound send every generated ancestry comparison into the future cone. |
| `SourceDerivedSpacetime.FaithfulRankSpatialCausalPlacement.ofIncomparableSpacelike`, `generatedBeforeEq_iff_sourceCausalLE`, `mem_interval_iff_sourceCausalInterval` | finite exact-order-embedding precursor | exact conditional finite theorem | For a forward placement, spatial separation inside every equal-height layer plus strict spacelikeness of every increasing-height nonancestor derives the converse cone-support clause. Exact two-way order/cone agreement, event separation, and exact interval transport then follow. The spatial readback, scale, edge-speed bound, and two geometric conditions are supplied. This has no density clause and is not by itself a causal-set faithful embedding. |
| `EventPopulation.SourceDerivedCausalChartInterface.separation_base`, `separation_all` | finite event separation | exact consequence of the interface | Exact base order/cone agreement and source-order antisymmetry derive base-chart injectivity; the overlap cocycle transports it to every supplied chart. Separation is not an independent field; the atlas, total visibility, and cone attachment are supplied. |
| `SourceDerivedSpacetime.BooleanDiamondPlacement.exactDiamondConeOrder`, `sourceOrderFramePacket_consequences` | finite non-chain control | exact constructed witness | The authenticated Boolean diamond inhabits the full standard-frame finite packet; all parent edges are null and its independent responses are spacelike. The standard gauge is not a physical event-frame derivation. |
| `SourceDirectionEinsteinShapePremises.constantMetricAmbiguity` | finite Einstein-shape algebra | exact conditional algebra | Nine source-direction balances, symmetric tensors, Ward/Bianchi, and connectivity imply one constant metric ambiguity without entropy-source, Newton, vacuum-reference, or physical-scale fields. |
| `sourceOrderEinsteinShape_from_minimal_source_directions` | finite same-event-type composition | exact conditional composition | Combines the finite source-order/frame consequences with a separately supplied tensor interface. The order does not construct or enter the tensor fields, steps, balances, or conservation laws, and no coordinate-difference identification with the constructed carrier follows. |

[MeanForceBoundary](../ObserverPatchHolography/EinsteinBranch/MeanForceBoundary.lean) proves cancellation of a mixed difference when two summands each omit a stepped variable. This supplies the combinatorial cancellation for disconnected clusters. [RegionalMoments](../ObserverPatchHolography/EinsteinBranch/RegionalMoments.lean) also proves the two-sign scalar derivative bound and the sharp one-third relative error of a common gain on two radii. The matrix-logarithm locality, Gibbs transport obstruction and conditional-information proof are finite analytical arguments. [Boundary series](../../code/matched_einstein_limit/boundary_locality/PROOF.md) · [Signed response and source tests](../../code/matched_einstein_limit/source_implication/README.md)

## Premises deliberately not proved

These appear either as fields of `ContinuumEinsteinPremises` and
`SmallBallPremises`, as `ScalingTailReceipt`, or as keys in the strict
manifest. They are not Lean axioms: they are ordinary theorem arguments.

| Premise family | Lean surface | Status boundary |
|---|---|---|
| Source-derived common-domain readouts and factorization | `TypedArrowCommutation`, `ReadoutNaturality`, manifest keys | One source tower must supply every readout; shared labels/digests alone are insufficient. |
| Continuum diamond modular kernel and local stress identification | `SmallBallPremises.continuumKernel` | Analytic/physical input. The polynomial integral only checks its coefficient. |
| Smooth fixed-volume small-geodesic-ball area expansion | `SmallBallPremises.fixedVolumeArea` | Imported continuum geometric identity, including its remainder control. |
| One common certified `o(ell^4)` family | `ScalingTailReceipt` | Full-tail statement; finite regression is insufficient. |
| Lorentzian regularity and all-timelike variation coverage | manifest keys and the hypothesis of `unit_timelike_determines` | Coverage and smoothness are not inferred from finite consensus. |
| Weak Ward identity | `ContinuumEinsteinPremises.ward` | Semiclassical conservation input. |
| Contracted Bianchi identity and metric compatibility | `ContinuumEinsteinPremises.bianchi`, manifest key | Smooth-geometric input. |
| Connected component | `ContinuumEinsteinPremises.connected` | Constants may differ between disconnected components. |
| Universal coupling (`UC`) | `ContinuumEinsteinPremises.universalCoupling` | The entropy and null channels must use the same stress source. |
| Vacuum reference (`VR`) | `ContinuumEinsteinPremises.vacuumReference` | Fixes the otherwise undetermined metric residue. |
| Independent physical scale | `ContinuumEinsteinPremises.physicalScale`, manifest stabilizer key | Identifies `kappa=8pi G`; SI conversion is separate. |
| Generic spatial event placement and edge-speed certificate | `RankSpatialCausalPlacement.spatial`, `edge_speed_sq` | The finite forward order-to-cone theorem does not select spatial coordinates or prove the speed bound. |
| Generic cone-support converse | `FaithfulRankSpatialCausalPlacement.cone_supported`, `ofIncomparableSpacelike` | Required for two-way order/cone agreement. It follows from supplied within-height spatial separation and strict spacelikeness of every increasing-height nonancestor, but neither condition is derived for a refinement family or physical event set. |
| Order-to-tensor identification | no constructor or theorem | The exact `1+3` source carrier is not identified with the supplied `Mat 3`, `eta 3`, and `Fin 4` tensor/step data. |
| Inhabited Einstein-admissible tower | `demoAdmissibleTower` (synthetic, `Geometry/EinsteinBranchInhabitant.lean`) | The synthetic inhabitant proves joint satisfiability of the premise clauses; a source-derived inhabitant is the open source-construction/certification problem. |

[AreaReadoutSpread](../ObserverPatchHolography/EinsteinBranch/AreaReadoutSpread.lean) bounds the difference between the entropy slopes of a balanced bit at two pairing strengths. A fixed area read with a smaller slope difference leaves a strictly positive residual at one of the preparations. The [resource calculation](../../code/matched_einstein_limit/source_implication/area_resources/PROOF.md) treats repeated measurements separately.

## Receipt non-vacuity and deletion boundary

The modules include explicit passing and failing finite receipts for repair,
boundary fibres, first-law data, MaxEnt tangents, scaling-family behavior,
normalization defects, connectivity, and scale stabilizers. The manifest maps
each key to an equality, inequality, limit, rank, conservation equation, or
stabilizer condition; no key maps to constant `True`.

`strictManifest_erase_required_fails` proves syntactic deletion failure.
Semantic independence of every receipt from every other receipt would require
an isolated full-tower countermodel for each receipt; neither the Lean
library nor the papers construct one.

[BisectedDiamonds](../ObserverPatchHolography/EinsteinBranch/BisectedDiamonds.lean) proves the cancellation of the directional marker Hessian and the three-clock recovery of the null Ricci coefficient in the centered small-diamond expansion. The clock, measure and stress identifications on a single physical source have independent [measurement tests](../../code/matched_einstein_limit/source_implication/bisected_diamonds/README.md).

[StaticMassFlux](../ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) checks the finite virial identity, integrated residual and two-shell clock bound for the isolated static weak-field test. [Free exterior clock comparison](../../code/matched_einstein_limit/source_implication/material_clocks/PROOF.md#a-single-pointer-comparison-of-freely-running-exterior-clocks)

[StaticAngularReadout](../ObserverPatchHolography/EinsteinBranch/StaticAngularReadout.lean) checks the six-axis inversion for weighted directional apertures and the static curvature coefficient under the clock trace hypothesis. [Native angular test and geometric controls](../../code/matched_einstein_limit/rate_geometry/README.md#static-null-curvature-from-a-directional-rim-and-clock-array)

[RegionalForce](../ObserverPatchHolography/EinsteinBranch/RegionalForce.lean) checks that a nonzero trace moment rules out every commutator dressing of a regional momentum at fixed boundary flux. [Native force moments](../../code/matched_einstein_limit/source_implication/directional_stress/translation/bridge_limit.json)

[OrdinaryProbeClocks](../ObserverPatchHolography/EinsteinBranch/OrdinaryProbeClocks.lean) proves the fixed-marginal clock covariance, the native two-rail binding-energy conversion and the sign of an ordinary positive addition on covered rails.

[RegionalModularReference](../ObserverPatchHolography/EinsteinBranch/RegionalModularReference.lean) proves the calibrated relative modular tangent, regional work conversion, crossing term and scalar logarithmic bounds.

[ConfirmedVisits](../ObserverPatchHolography/EinsteinBranch/ConfirmedVisits.lean) verifies the finite trial and return ceilings, clock recurrence root, rail work, square of the deep shell slope and integrated support bound.
