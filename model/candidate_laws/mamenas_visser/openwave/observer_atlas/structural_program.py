"""Bounded constructions and deciding tests for the Structural route."""

from dataclasses import dataclass


@dataclass(frozen=True)
class WorkPackage:
    key: str
    title: str
    gates: tuple[str, ...]
    after: tuple[str, ...]
    size: str
    method: str
    pass_criterion: str
    stop_criterion: str
    deliverable: str
    sources: tuple[tuple[str, str], ...]


PROGRAM_SUMMARY = (
    "Find one law whose observers supply the premises of the OPH theorem chain. The first "
    "one-cell tests check the complete accessible current and the preserved five-level matter "
    "code on each registered law and each specified combination. The table isolates delivery "
    "and the quadrupole for the Mamenas–Visser controls. Require the rank-three channel, "
    "exactly twelve visible current directions and consensus proofs on the same source. "
    "Interval Echo remains the OpenWave "
    "pin. The proposed packages sit under the Structural route. A component test may begin "
    "when its own source and instrument are fixed. The dependencies state what the completed "
    "package consumes."
)

VARIANTS = (
    ("P0", "Fresh comparison stocks; product delivery", "Qₚ = 0", "Registered baseline control"),
    ("PQ", "Fresh comparison stocks; product delivery", "Paper Qₚ", "Comparison proposal"),
    ("R0", "Live comparison outputs retained", "Qₚ = 0", "Complete instrument specification required"),
    ("RQ", "Live comparison outputs retained", "Paper Qₚ", "Complete instrument specification required"),
)

PROGRAM_RULES = (
    "Count progress by discharged premises on a named source, observable, domain and control. "
    "A further test must distinguish an unresolved alternative; repeated instances of an exact "
    "exclusion do not justify a larger run.",
    "Use the working descriptions X or marked excitation, clear-triplet transition, and retained "
    "neutral product. A gauge-compatible label on a prepared interface does not identify a W, "
    "gluon, electron or neutrino on another source.",
    "Keep every sign, location, failure, refusal and acceptance probability. Computed outcome "
    "laws and sampled records have separate roles. Declared architecture is permitted; its "
    "independent origin and its production by a narrower law are separate claims.",
    "Test the Mamenas–Visser material register with Interval Echo seam memory and coherent "
    "exchange as a design hypothesis. Specify the operation and record map on the combined "
    "source. Retain the registered laws and supplied controls as distinct constructions. "
    "Larger runs and OpenWave filings stay on hold until an exact scoped review releases the work.",
)

_LAW = "model/candidate_laws/mamenas_visser/"
_OW = _LAW + "openwave/"
_GAUGE = "model/experiments/mamenas_visser_family_measurements/gauge_symmetry/README.md"
_LAW_SELECTION = "model/candidate_laws/CANDIDATE.md#select-one-law-for-the-oph-theorem-chain"
_JOINED_SEAM = "model/experiments/joined_seam/README.md"

WORK_PACKAGES = (
    WorkPackage(
        key="contracts",
        title="Specify the four delivery and current variants",
        gates=("construction",), after=(),
        size="Two six-level ports, separate witness stocks and an untouched reference.",
        method=(
            "Write the complete operation for each table entry, with the same carrier, clock, "
            "witness schedule, posted settings and endpoint order. For fixed posted s, compare product Kraus operators "
            "(W Pᵢ) ⊗ (W Pⱼ) with retained Kσij = [(W Pᵢ) ⊗ (W Pⱼ)](I + σ SWAP)/2. "
            "Specify how an actual source supplies independent witness stocks; a live unknown "
            "register is never cloned or reused as an independent eight-shot bank. Include the "
            "traceless-Q control. Record exactly when sector/location and comparison signs are "
            "committed. A version retaining location coherence is a separate declared instrument. "
            "Claims about endogenous feedback need fresh witness records from each changed "
            "process; the old archive is no native run of paper Qₚ."
        ),
        pass_criterion="Complete outcome maps preserve total probability, respect local custody and reproduce their declared observer records for all covered inputs, including an entangled spectator.",
        stop_criterion="Reject an undefined retention rule, a hidden preparation oracle, postselection without its complementary outcomes, or reuse of an ancestor's receipt as evidence for a changed map.",
        deliverable="An immutable candidate contract and full-Kraus check for each arm, with parameter and preparation ancestry. No change to either registered law.",
        sources=(("Common-law selection programme", _LAW_SELECTION),
                 ("Joined seven-level write, rank-three channel and transport", _JOINED_SEAM),
                 ("Registered seam and witnesses", _LAW + "SPEC.md"),
                 ("Retained output custody", _OW + "stock_transport/README.md"),
                 ("Full and traceless current controls", _GAUGE)),
    ),
    WorkPackage(
        key="record-repair",
        title="Resolve the repair contract independently of transport",
        gates=("repair",), after=("contracts",),
        size="One seam for the counterexample; the smallest overlapping-seam diamond for confluence.",
        method=(
            "Apply every variant to the covered opposite-sector disagreement. Retained SWAP "
            "can move the mark but preserves total mark count one; it cannot make the two "
            "sector labels equal. Either construct a different repair that meets the stated "
            "quotient contract, or justify a quotient of shared observer assertions with an "
            "explicit map to the physical records. Preserve nontrivial disagreements, protected "
            "information and the original counterexample. Prove descent and the required "
            "overlap diamonds on that declared quotient."
        ),
        pass_criterion="A measured record map and finite termination/confluence proof establish the intended shared fact on the same construction.",
        stop_criterion="Keep PR-01 blocked if covered disagreement persists, or if agreement is achieved only by erasing the distinction the physical claim requires. Mark movement alone does not pass this package.",
        deliverable="A repair theorem or a scoped obstruction, with the exact quotient and its observer interpretation.",
        sources=(("Candidate repair counterexample", _LAW + "EVALUATION.json"),
                 ("Joined wedge fork and guarded repair", _JOINED_SEAM + "#consensus-on-two-overlapping-seams"),
                 ("Coherent joined guard and flight-order test", "model/experiments/joined_seam/REPAIR_EPOCH.md"),
                 ("Full intercell witness and protected address test", "model/experiments/joined_seam/SAME_SOURCE_EPOCH.md"),
                 ("Fixed-contrast mismatch identity", "model/experiments/mamenas_visser/README.md")),
    ),
    WorkPackage(
        key="transfer",
        title="Carry the original quantum record through a real gateway",
        gates=("transport",), after=("contracts",),
        size="One seam, then two owners joined by one certified gateway; three or four owners only for the corresponding reach claim.",
        method=(
            "Use an unlike-sector payload entangled with an isolated reference and retain every "
            "arrival and stay. Compare original-stock transport with erase-and-reprepare and "
            "ordinary product delivery. The retained fixed-setting forecast is arrival 1/2, "
            "one quarter per sign; product delivery gives zero. Read reference fidelity as well "
            "as the mark. Separately test a same-sector entanglement witness and a location "
            "interference fringe. Existing four-port-seam transport crosses only one owner "
            "gateway. Reaching a third owner exceeds the tested two-owner material component; "
            "exceeding the two-edge shared-sign range requires three actual gateways and four owners."
        ),
        pass_criterion="The same payload and reference records arrive with the complete predicted throughput and frame correction. A coherent-flight claim needs a finite coherence-preservation implication or a terminal fringe on separate held cohorts; intermediate reads must not destroy the continued specimen.",
        stop_criterion="A moving label without its reference fails quantum transport. A location write that destroys the fringe stops the coherent-flight claim while retaining the internal-transport result.",
        deliverable="Full arrival, reference and failure tables; a composed transfer theorem; separate reviews of purity, stability and reach for the changed delivery.",
        sources=(("Transfer theorem, path and fringe controls", _OW + "stock_transport/README.md"),
                 ("Registered material and shared-sign reach", _OW + "row_11/large_slice/boson_search/photon_routes.md")),
    ),
    WorkPackage(
        key="charge-decoder",
        title="Resolve the complete observer-accessible current",
        gates=("gauge", "identity"), after=("contracts",),
        size="One cell; a three-qutrit determinant stock and calibrated weak and phase references.",
        method=(
            "On each registered law and each declared combination, freeze the material and "
            "allowed observer histories. Determine the full reversible response on their "
            "effects, its null directions and its commutator closure. Test that the twelve "
            "port responses span it faithfully. Bind declared preparations to their actual "
            "instrument. The joined programme supplies exactly twelve directions on its "
            "successful-return menu. Check completeness as the allowed history interface grows. "
            "Compare a clear quantum, a mark, a determinant triple, an orthogonal product "
            "triple and a colour-adjoint control. Calibrate colour and weak Casimirs, signed "
            "hypercharge and the weak-axis reading on a frozen candidate menu. Use a responsive "
            "colour control and a relative-phase reference: the determinant has trivial colour "
            "action and three fundamental U(1) units, although its density is unchanged. "
            "Read its antisymmetric projector through controlled exchanges and three-cycles, "
            "with all admissions counted; product stocks have fidelity at most 1/6. Compare "
            "full and traceless Q under each actual instrument. Their phase cancels in the "
            "fixed-common-setting, sector-committed retained map without a coherent bypass."
        ),
        pass_criterion="The twelve port responses span the complete local reversible observer response, including the centre, and close under commutators. Calibrated records distinguish the enrolled charge classes. The gauge theorem also consumes endogenous overlap rechartings through the same response.",
        stop_criterion="Stop the complete twelve-response claim at an invisible or additional independent direction. A matrix rank alone leaves instrument visibility unproved. Test a changed reference or operation on its declared history menu.",
        deliverable="An operational charge table and detector-confusion table, with the finite response theorem and source scope. Three same-sign fundamental units give a determinant character, not a physical electron or general charge-quantization theorem.",
        sources=(("Restricted and extended Interval Echo menus", "model/candidate_laws/interval_echo/CURRENTS.md"),
                 ("Exact addressed Interval Echo current", "model/experiments/interval_echo_gauge/one_cell_addressed/README.md"),
                 ("Joined current and visible-centre controls", _JOINED_SEAM + "#complete-response-on-the-addressed-menu"),
                 ("Material clock and matched current", "model/experiments/joined_seam/CURRENT_EPOCH.md"),
                 ("Joint chart and carried-frame discriminator", "model/experiments/joined_seam/RECHART.md"),
                 ("Running hand, native centre and finite group checks", _JOINED_SEAM + "#running-hand-and-finite-group-checks"),
                 ("Implemented twelve-current service", "model/experiments/joined_seam/PROGRAM_TURN.md"),
                 ("Central phase after coarse count commitment", _OW + "stock_transport/count_phase/README.md"),
                 ("Prepared twelve-current interface and stocks", _OW + "row_11/large_slice/COLLECTIVE_PORT_CURRENT.md"),
                 ("Ordinary phase erasure and coherent reference", _GAUGE),
                 ("Matter classes and measured premises", "code/defect_particle_classes/PROOF.md")),
    ),
    WorkPackage(
        key="matter-code",
        title="Construct a preserved five-level matter code",
        gates=("gauge", "identity"), after=("charge-decoder",),
        size="One-cell 3 ⊕ 2 reference, followed by one real gateway on the declared encoded source.",
        method=(
            "Test preparation, action and readout on one cell for each registered law and "
            "each specified combination. Certify the obstruction for the unchanged 3 ⊕ 3 "
            "vector action. Its weak centre acts trivially, including after adjoining a "
            "weak-singlet seam memory, so it admits no equivariant weak doublet. Build a "
            "separate 3 ⊕ 2 control, or a proved encoding with a different effective action. "
            "A concrete trace-balanced reference uses colour Aₚ = hat(vₚ/2) + iQₚ and weak "
            "Bₚ = −i σ(vₚ)·τ/4 − (tr Aₚ)I₂/2, with τ the Pauli matrices. "
            "Check weak Casimir 3/4, hypercharge balance, the global Z₆ kernel and the exterior "
            "matter table. Prove that every local operation, including failed branches and "
            "frame transport, preserves the code or records bounded leakage. Read the same "
            "code after a gateway transfer. Keep the Interval Echo lift as a separate reference."
        ),
        pass_criterion="An implemented preparation and complete instrument preserve the stated code, gauge action and observer readout, with a same-source attachment to the matter theorem.",
        stop_criterion="Stop an embedding that keeps the old integer-spin action while claiming a doublet, exceeds its frozen leakage budget, or verifies the quotient only on a supplied reference.",
        deliverable="A source-to-code intertwiner, closure/leakage bounds, centre-kernel proof and complete matter readout table. A declared primitive is labelled as such.",
        sources=(("Five-level matter and occupation premises", "code/defect_particle_classes/PROOF.md"),
                 ("Gauge action and global quotient", "paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex"),
                 ("Configured Interval Echo five-level control", "model/experiments/interval_echo_gauge/port_phases/README.md")),
    ),
    WorkPackage(
        key="fermion-transport",
        title="Build a fermionic hopping test and a separate spin test",
        gates=("identity",), after=("contracts",),
        size="A central triangle and its three neighbours with declared boundary flux, or an equivalent three-arm seam patch.",
        method=(
            "Use quantum edge X and Z operations, a branching convention and a modified Gauss "
            "constraint; public SWAP-sign bits alone supply no such algebra. Construct dressed "
            "hops preserving the constraint. Compare the two nonzero three-hop orderings "
            "tᵢₗ tₖᵢ tᵢⱼ and tᵢⱼ tₖᵢ tᵢₗ on two identical excitations, with the same final "
            "occupation and residual quantum gauge/reference channels. Prove disjoint-hop "
            "commutation and the minus relation on every covered local triple. Calibrated "
            "interference can test the antecedent or independently check the conclusion, "
            "with commuting-hop and copied-path controls. Independently test the whole core "
            "and attached seam record at 2π, 4π and crossed π turns, with spin Casimir 3/4 "
            "and its connection to antisymmetric occupation."
        ),
        pass_criterion="The established nonzero, local, Gauss-preserving hop relations discharge the finite exchange theorem. A physical fermion claim separately discharges the full-core spin, occupation and dimensional-attachment premises. Direct detection of the inferred exchange is an independent check.",
        stop_criterion="Zero hop amplitudes, a manually inserted path phase or a signed classical register do not establish exchange. A 2D bosonization equivalence alone supplies no physical 3+1D spin or chirality.",
        deliverable="A finite constrained hopping construction and exchange receipt, plus a separately scoped spin-attachment theorem or obstruction.",
        sources=(("Local hopping criterion", "https://arxiv.org/abs/cond-mat/0302460v2"),
                 ("Exact 2D bosonization and Gauss constraint", "https://arxiv.org/abs/1711.00515v2"),
                 ("Spin and occupation attachment", "code/defect_particle_classes/PROOF.md"),
                 ("Whole-frame and addressed-spin controls", _OW + "row_06/field_readout_closure/README.md")),
    ),
    WorkPackage(
        key="neutral-inertia",
        title="Separate the finite inertia theorem from source formation",
        gates=("transport", "refinement"), after=("transfer",),
        size="One source seam, then the eight-site logical guide on its 20-owner host; larger guides only for a specified comparison.",
        method=(
            "For the Qₚ = 0 guide, derive m = ℏ T tan(γ)/ℓ² using independently compared clock "
            "and rod records. At equal positive posting and matched T, the sector-1/sector-0 "
            "ratio is tan(k₁ f(s))/tan(k₀ f(s)); retain its domain and the zero-posting outcome. "
            "This equal-posting ratio differs from the comparison with a fixed maximum-posting "
            "reference and its 0.3 gate. A closed form is an earned finite result. Compare both sectors under matched "
            "cadence changes; a change made only to the weak arm does not prove that their "
            "common-cadence ordering reverses. Enroll hot donors from an independently fixed "
            "formation rule, using a support-preserving herald or matched calibration stocks. "
            "Join donor cooling, collector current, flight and apparatus work on each actual "
            "release. Archived settings do not establish archived decay events. Changed Q or "
            "delivery requires a fresh clock and guide identity before this formula applies."
        ),
        pass_criterion="The same-specimen records establish the finite inertia implication with uncertainty. A source-intrinsic claim also predicts held guide/clock comparisons and resolves source formation, controller work and selection ancestry.",
        stop_criterion="Stop the intrinsic-mass inference if it only reads back a chosen guide parameter or changes under a purportedly equivalent calibration. Keep the scoped transport-inertia result and every contrary control.",
        deliverable="An all-posting finite theorem and ratio table, a separate source-formation protocol, and a blind flight prediction from standing phase, rod and clock readings. OW-09 filing remains held for its own exact-version review.",
        sources=(("Measured inertia inverse and controls", _OW + "row_09/weak_inertia/DESIGN.md"),
                 ("Source-linked current", _OW + "row_09/current_attachment/README.md"),
                 ("Neutral-product source and benchmark scope", _OW + "row_09/README.md")),
    ),
    WorkPackage(
        key="family-operator",
        title="Attach a family operator before testing mass ratios",
        gates=("families",), after=("contracts",),
        size="One declared rank-three band; held gateway environments only where the operator changes.",
        method=(
            "Freeze the band, its isolation error and the physical threefold action. Verify "
            "invariance and the commutator with that action before applying the circulant "
            "formula. A real symmetric operator commuting with the real 1 ⊕ 2 face action "
            "of C₃ has a doublet; a real operator "
            "without that covariance need not. Derive the symmetric and handed coefficients "
            "from the declared process and attach their readings to the same identified "
            "family's energy or recoil. The values |b|/a ≈ 0.70710 and phase ≈ 0.22222 radians come "
            "from measured masses and are comparison targets. Qₚ acts on colour; a colour-singlet "
            "family needs its own proved coupling. A common U(1) phase does not split equal "
            "charges by itself."
        ),
        pass_criterion="A band calculation passes on its proved action and spectrum. A lepton-spectrum claim also needs the same source's charge, matter-code, spin and scale attachments, then independently fixed predictions for both held mass ratios with uncertainty.",
        stop_criterion="Stop a scalar or degenerate assignment on its stated band, a fit presented as a held-out prediction, or eigenphases with no energy readout. Do not extend a C₃ degeneracy to every real law or gateway.",
        deliverable="Band/action certificate, operator provenance, same-source spectrum attachment and a held-out comparison with failures retained.",
        sources=(("Face-corner family structure", "paper/screen_microphysics_and_observer_synchronization.tex"),
                 ("Conditional circulant identity", "extra/koide_identity_from_positive_c3_face_circulants.tex"),
                 ("Both Q settings and measured clock lines", _GAUGE)),
    ),
    WorkPackage(
        key="signed-propagation",
        title="Test a signed propagating mode on its own records",
        gates=("transport", "refinement"), after=("contracts",),
        size="A four-owner path for the reach claim; the smallest phase-resolving patch for the proposed field equation.",
        method=(
            "Freeze a launch and read both signed phase quadratures, source/receiver work and "
            "independently ranged arrival records. Test matched and offset backgrounds: the "
            "pure-stock minus probability sin²(d)/2 is even at d = 0 but can have a signed "
            "first-order response about an offset. Derive and test the actual mode equation, "
            "its gap, spatial symbol, zero-momentum three-quadrature response and two transverse "
            "responses. Bind the actual oscillator and source-counting hypotheses before "
            "using a Maxwell-composition theorem. A colour-adjoint clear "
            "transition requires another attachment for a photon claim. Re-derive reach and "
            "record-dependence bounds for each changed delivery and schedule."
        ),
        pass_criterion="The same source-linked mode has the claimed record range and signed response. Material transfer is required for a material-mediated claim; clock, momentum, gauge and gap premises are required for the corresponding physical wave interpretation.",
        stop_criterion="Stop when a proved reach bound excludes the range, the proposed recurrence fails, or the reader erases the deciding phase. Nonidentity at an antipodal gateway alone does not pass a wave test.",
        deliverable="A complete mode-to-record map, finite propagation equation and held range/phase controls; a scoped obstruction if the mode fails.",
        sources=(("Registered reach and recurrence tests", _OW + "row_11/large_slice/boson_search/photon_routes.md"),
                 ("Circular reference sensitivity", _OW + "row_11/large_slice/boson_search/PHOTON_TRANSVERSE_SIGNS.md"),
                 ("Finite Maxwell-composition premises", "Lean/Screen/LightSignalMaxwellComposition.lean"),
                 ("Signed overlap and booked turn", _LAW + "SPEC.md")),
    ),
    WorkPackage(
        key="scale-and-budget",
        title="Justify scale claims and the size of the next run",
        gates=("refinement", "review"), after=("contracts",),
        size="Fixed small observers and a justified local causal region; 20, 80 and 320 cells only when a declared comparison needs them.",
        method=(
            "Define position, momentum, time and energy through observer records, then prove "
            "their scale and refinement maps with error bounds. Distinguish a small numerical "
            "test from a physical universe whose entire horizon has that size. A measured "
            "local precursor can close a macroscopic theorem without simulating a Compton "
            "wavelength or directly detecting its conclusion. Before scaling, specify the "
            "unresolved size-dependent reading, required causal extent, precision or power, "
            "cost ceiling and comparison that can fail. Review the applicable structural "
            "packages and the exact candidate before releasing a named run."
        ),
        pass_criterion="The larger region resolves a named uncertainty that a smaller certified region cannot resolve. Native topology or causal questions may use native units. Claims in physical units or a refinement limit additionally require the calibrated scale map; a finite proof can remove the need for a larger run.",
        stop_criterion="Keep larger runs held when they only repeat an exact exclusion, change seeds without a size effect, or use more cells as a substitute for a physical scale map.",
        deliverable="An operational scale theorem and a bounded run-admission decision, including required reruns of stability, response, repair and reach after a candidate change.",
        sources=(("Executable model and physical refinement", "docs/OPH_EXECUTABLE_HYPOTHESIS.md"),
                 ("Independent rod tests", _OW + "row_20/independent_rod/README.md"),
                 ("Certified slice geometry", "model/experiments/mamenas_visser_formation/lss202_geometry/AUDIT.md"),
                 ("Separate Interval Echo domains", "model/candidate_laws/interval_echo/SPEC.md")),
    ),
)
