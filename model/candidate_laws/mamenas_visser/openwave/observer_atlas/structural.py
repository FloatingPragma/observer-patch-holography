"""Observer evidence and stopping points for the Structural route."""

from dataclasses import dataclass


@dataclass(frozen=True)
class StructuralGate:
    key: str
    title: str
    after: tuple[str, ...]
    records: str
    implication: str
    pass_criterion: str
    stop_criterion: str
    scope: str
    sources: tuple[tuple[str, str], ...]
    status: str = "unresolved"


STRUCTURAL_SUMMARY = (
    "For each claim, identify what observers measure, compare and record as shared facts. "
    "Find the finite implication and test its first unresolved premise on the same construction "
    "and domain. The dependencies show what a completed claim uses. Begin a component test "
    "as soon as its own source and instrument are fixed. When the records establish every "
    "hypothesis, credit the conclusion with propagated uncertainty. The conclusion may fall "
    "below direct detector sensitivity."
)

STRUCTURAL_HOLD = (
    "An explicit review can release specified work on its named construction once its applicable "
    "gates are discharged. Give a reason for every gate the work can proceed without."
)

_LAW = "model/candidate_laws/mamenas_visser/"
_OPENWAVE = _LAW + "openwave/"
_FAMILIES = "model/experiments/mamenas_visser_family_measurements/"

STRUCTURAL_GATES = (
    StructuralGate(
        key="construction",
        title="Freeze the construction and observer records",
        after=(),
        records=(
            "Bind the law, carrier, booking order, preparation, local clocks, instruments and "
            "allowed references to an immutable revision. Specify each observer's complete outcome "
            "alphabet and what two observers compare."
        ),
        implication=(
            "The source and record map fix which measurement can discharge each finite hypothesis. "
            "Carrier, code, repair, schedule and readout may be declared primitives of the complete "
            "native construction. A claim that a narrower source supplies one needs an implementation proof."
        ),
        pass_criterion=(
            "Record the replayable specification, a trace from each premise to its readout, "
            "and the declared choices, calibrations, uncertainty and falsifying outcomes."
        ),
        stop_criterion=(
            "Stop if the claim depends on an unspecified operation, a simulator-only reading, "
            "or a measurement on another source without a proved connection on the claimed domain."
        ),
        scope=(
            "The registered Mamenas–Visser law uses Qₚ = 0. Treat the paper-Qₚ product service, "
            "its traceless control, and any coherent reference or retained comparison as distinct "
            "tested constructions or instruments with their own scope. Interval Echo has separate evidence."
        ),
        sources=(
            ("OPH proof instructions", "AGENTS.md#closing-a-physical-premise"),
            ("Registered Mamenas–Visser specification", _LAW + "SPEC.md"),
            ("Candidate law definitions", "model/candidate_laws/CANDIDATE.md"),
        ),
    ),
    StructuralGate(
        key="repair",
        title="Test repair and shared agreement",
        after=("construction",),
        records=(
            "Enroll a representable disagreement. Compare both readings before and after a booked "
            "repair and after competing orders of overlapping repairs. Keep failed and idle outcomes."
        ),
        implication=(
            "For the PR-01 contract, strict descent in a well-founded order and local confluence "
            "imply termination and a common normal form on the protected record quotient."
        ),
        pass_criterion=(
            "Establish descent and the required overlap diamonds on that quotient for every "
            "covered repair, and verify that its normal form has the stated shared readings."
        ),
        stop_criterion=(
            "Start with the existing PR-01 counterexample. It stops the ordinary repair claim "
            "at a fixed covered disagreement. Stop a changed repair if it likewise fixes a "
            "covered disagreement or gives incompatible terminal records."
        ),
        scope=(
            "Ordinary Mamenas–Visser service keeps sharp opposite sectors opposite at every contrast. "
            "The finite proof decides that test without a fresh run. A common turn preserves "
            "within-sector mismatch for both Qₚ settings. Pinching can remove between-sector "
            "coherence. Retained SWAP with the same sector commitment can move the mark but "
            "preserves total mark count one, so the opposite-sector repair obstruction persists. "
            "A different repair or justified record quotient needs its own contract."
        ),
        sources=(
            ("Candidate premise assessment", _LAW + "EVALUATION.json"),
            ("Exact mismatch identity and exchange control", "model/experiments/mamenas_visser/README.md"),
        ),
        status="blocked",
    ),
    StructuralGate(
        key="gauge",
        title="Verify the gauge response and matter lift",
        after=("construction",),
        records=(
            "Compare independent signed current responses, a phase reference for the central direction, "
            "composed controls and actual overlap rechartings. Measure the protected code's centre "
            "action, weak doublet and colour response against resolving standards."
        ),
        implication=(
            "The compact Lie-type theorem uses the exact A1 response and A2 endogenous recharting "
            "hypotheses on the derived A₅ carrier module, with rechartings acting through the same "
            "response. The separate trace-balanced five-level action has a Z₆ kernel and its "
            "declared exterior powers give the matter multiplets."
        ),
        pass_criterion=(
            "Establish the response premises on the declared native menu and prove that the same "
            "process implements the matter action and preserves its readout."
        ),
        stop_criterion=(
            "First compare the existing full-Qₚ and traceless-Qₚ records under ordinary delivery "
            "and with the coherent bypass. Ordinary delivery erases the difference exactly. "
            "Stop a claimed complete response at an invisible current or an unimplemented "
            "recharting. Test the matter action on its own protected code."
        ),
        scope=(
            "Qₚ = 0 gives six ordinary responses. Paper Qₚ gives twelve matrix directions and "
            "eleven ordinary responses. The coherent bypass resolves the central direction on its "
            "apparatus. Adding retained SWAP before endpoint sector commitment does not expose "
            "that central phase. The six-level representation acts as U(3) × SO(3) and the five-level "
            "matter lift is a separate implementation."
        ),
        sources=(
            ("Gauge response and reference controls", _FAMILIES + "gauge_symmetry/README.md"),
            ("Gauge premises and matter action", "paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex"),
            ("A1 and A2 realization boundaries", "claims/axiom_registry.yaml"),
            ("Branch phase identity", _OPENWAVE + "row_02/BranchPhase.lean"),
        ),
    ),
    StructuralGate(
        key="transport",
        title="Test what crosses an owner boundary",
        after=("construction",),
        records=(
            "Enroll blind source changes. Compare signed flux, source and receiver records, local "
            "work and all missed arrivals. For a wave claim, compare phase and frequency on "
            "independently ranged paths with calibrated clocks. For a neutral-product claim, "
            "enroll parent transitions by an independent source clock and read the current "
            "and flight of the retained daughter."
        ),
        implication=(
            "A same-source transfer map connects the measured launch to the received material "
            "or field record. A volume or wavelength claim also needs the hypotheses of its "
            "propagation or refinement theorem."
        ),
        pass_criterion=(
            "The complete records or a finite proof establish the claimed transfer and distinguish "
            "it from shared-setting replies and local receiver work. Test the claimed mode on the "
            "smallest carrier that resolves the distinction."
        ),
        stop_criterion=(
            "Stop the same mechanism if its complete record is source-independent or an exact "
            "reachability bound excludes its claimed range. A shared-sign reply supports its own "
            "signal claim."
        ),
        scope=(
            "On the registered 10M cut, ordinary material influence stays within the active "
            "owner pair. The archive probe resolves shared-sign changes two hops away and "
            "rejects the tested free nearest-neighbour wave recurrence. Paper Qₚ can turn clear "
            "stocks at an antipodal gateway while preserving the marked identity turn and both "
            "addressed sector labels. For pure stocks at angle d, the SWAP minus probability "
            "is sin²(d)/2. It is even about a matched pair and has a signed linear response "
            "at offsets with nonzero slope. The formation archive records booking settings. "
            "A separate retained preparation joins donor and collector records with calibrated "
            "current and two-lag flight readings of the product."
        ),
        sources=(
            ("Material and shared-sign route controls", _OPENWAVE + "row_11/large_slice/boson_search/photon_routes.md"),
            ("SWAP calibration and contrast", _LAW + "SPEC.md#a-booked-seam"),
            ("Archived settings and retained-product protocol", _OPENWAVE + "row_09/formation_enrollment/README.md"),
            ("Same-product current calibration", _OPENWAVE + "row_09/current_attachment/README.md"),
            ("Same-product flight clocks and inertia", _OPENWAVE + "row_09/weak_inertia/README.md"),
            ("Light-signal finite premises", "Lean/Screen/LightSignalMaxwellComposition.lean"),
        ),
    ),
    StructuralGate(
        key="identity",
        title="Identify the same mobile defect by charge and spin",
        after=("gauge", "transport"),
        records=(
            "Compare calibrated electric and gauge records, a whole-object spin fringe or "
            "whole-core exchange, and the same identity readings after transfer. Calibrate the "
            "colour-null test on a responsive preparation."
        ),
        implication=(
            "The exterior labels classify the measured matter multiplet. The spin and occupation "
            "theorem also requires the physical spin action and its Gauss-sector lift to the "
            "same defect."
        ),
        pass_criterion=(
            "Establish the charge and required spin representation on the transported preparation. "
            "Test full-object exchange or prove its sign from established hypotheses when the "
            "claim includes statistics. Keep reference, uncertainty and preparation failures."
        ),
        stop_criterion=(
            "Stop a species assignment if the tested record identifies only a sector, or if a "
            "competing full-object identity gives the same record at the claimed resolution."
        ),
        scope=(
            "The X charge readout equals the finite marked-sector projector. A collective "
            "addressed half-spin turns with a negative fringe while the measured whole spatial "
            "frame returns +1. These tests establish distinct observer readings."
        ),
        sources=(
            ("X charge readout and finite identity", _OPENWAVE + "row_11/large_slice/lepton_search/electron_spin_charge.md"),
            ("Addressed and whole-frame spin controls", _OPENWAVE + "row_06/field_readout_closure/README.md"),
            ("Exterior matter and occupation premises", "code/defect_particle_classes/PROOF.md"),
        ),
    ),
    StructuralGate(
        key="families",
        title="Distinguish families independently of mass",
        after=("identity",),
        records=(
            "Identify the mobile flavours with independent interaction or decay records. On those "
            "same preparations, compare native phase, rest-energy or recoil records under one "
            "clock and momentum calibration."
        ),
        implication=(
            "A proved attachment of the measured family operator to the energy or recoil "
            "record gives the spectrum of the identified excitations. If the positive square "
            "roots of the masses are eigenvalues of the declared balanced circulant, their "
            "Koide quotient is 2/3. The phase and the attachment to physical masses need "
            "independent evidence."
        ),
        pass_criterion=(
            "Distinguish the competing family assignments before comparing with the target spectrum. "
            "Freeze the law and calibration, hold out target masses and propagate the complete "
            "measurement errors into the predicted readings."
        ),
        stop_criterion=(
            "Stop the held-out spectrum claim if the proposed labels are degenerate, the native "
            "line span excludes the mass assignment, or the discriminatory ratio selected the "
            "operator or reader."
        ),
        scope=(
            "An operator commuting with A₅ is scalar on a single irreducible triplet. A real "
            "symmetric C₃ gateway compression has a degenerate pair. The tested paper-Qₚ clock "
            "lines are narrower than the registered lines. Extended defects and other native "
            "family operators need their own theory and records."
        ),
        sources=(
            ("Charged-family intensities, clocks and controls", _FAMILIES + "charged_leptons/mass/README.md"),
            ("Both current settings and measured line spans", _FAMILIES + "gauge_symmetry/README.md"),
            ("Face-corner fibres and family attachment", "paper/screen_microphysics_and_observer_synchronization.tex"),
        ),
    ),
    StructuralGate(
        key="refinement",
        title="Establish physical units and refinement",
        after=("construction",),
        records=(
            "Compare independent clock, rod and energy records on the same preparations at "
            "enrolled scales. Identify the physical preparation and readout for any laboratory "
            "comparison and reserve independent observations."
        ),
        implication=(
            "A proved scale map and the measured local antecedent imply the stated macroscopic "
            "records when the refinement, calibration and any applicable transport hypotheses are "
            "established. For gravity, carry the measured overlap normalization into the theorem "
            "for clock and trajectory records."
        ),
        pass_criterion=(
            "Bind the units, refinement estimates and complete uncertainty to the declared "
            "observable domain. Show which records fixed the calibration and which test the implication."
        ),
        stop_criterion=(
            "Stop a physical identification at incompatible ruler or clock readings, an unproved "
            "transfer from chart units, or an error bound outside the claimed resolution."
        ),
        scope=(
            "Apply this gate to claims using physical scales or a refinement limit. The registered "
            "relay rods fail the tested Euclidean and common-round-sphere interpretations. The "
            "level-202 index is an observation-selected input. A larger cut cannot supply a scale map."
        ),
        sources=(
            ("Independent rod and held range tests", _OPENWAVE + "row_20/independent_rod/README.md"),
            ("Executable and physical refinement premises", "docs/OPH_EXECUTABLE_HYPOTHESIS.md"),
            ("Inference and evidence grades", "docs/registers/README.md#statuses"),
        ),
    ),
    StructuralGate(
        key="review",
        title="Audit the chain and decide whether to resume",
        after=("construction", "repair", "gauge", "transport", "identity", "families", "refinement"),
        records=(
            "Bind each premise, shared readout, negative control, proof and uncertainty budget "
            "to one immutable source and exact evidence version. Record each applicable gate "
            "and why the claim does not depend on any gate left out."
        ),
        implication=(
            "Once every premise is discharged, the chain establishes the supported observer "
            "consequence on its stated domain. A scoped result retains its own evidence grade."
        ),
        pass_criterion=(
            "An independent review verifies the applicable gates for the named construction "
            "and records an explicit decision to resume the specified work."
        ),
        stop_criterion=(
            "Keep Smart and Showy on hold unless the review clears the applicable gates and "
            "explicitly releases the work. Checklist marks track work only."
        ),
        scope=(
            "Local route release and OpenWave filing are separate decisions. Each filed row "
            "requires its own exact-version audit, criterion assessment and authorization."
        ),
        sources=(
            ("Evidence grades and exact premise closure", "docs/registers/README.md#statuses"),
            ("OpenWave exact-version review and filing", "docs/OPENWAVE_SUBMISSION_GUIDELINES.md"),
            ("OpenWave package archive", "openwave/README.md"),
        ),
    ),
)
