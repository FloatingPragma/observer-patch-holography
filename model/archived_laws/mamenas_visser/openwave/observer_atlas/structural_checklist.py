"""Scoped observer witnesses for the Structural premise checklist."""

from dataclasses import dataclass


@dataclass(frozen=True)
class PremiseCheck:
    key: str
    title: str
    scope: str
    reason: str
    status: str
    sources: tuple[tuple[str, str], ...]


_JOINED = "model/experiments/joined_seam/"
_CANDIDATES = "model/candidate_laws/CANDIDATE.md#select-one-law-for-the-oph-theorem-chain"
_HISTORY = _JOINED + "SAME_SOURCE_EPOCH.md"
_PROGRAMME = _JOINED + "PROGRAM_TURN.md"
_CLOCK = _JOINED + "RUNNING_CLOCK.md"
_AUDIT = _JOINED + "PREMISE_AUDIT.md"
_PROJECTION = _JOINED + "INFORMATION_PROJECTION.md"
_THREE_SEAMS = _JOINED + "THREE_SEAM_EPOCH.md"
_RECHART = _JOINED + "OVERLAP_RECHART.md"

STRUCTURAL_CHECKS: dict[str, tuple[PremiseCheck, ...]] = {
    "construction": (
        PremiseCheck(
            key="seam-write",
            title="Specify the directed write and full-stock exchange",
            scope="Joined prototype, 49 compact and 196 clocked blank-collar two-port columns.",
            reason=(
                "The joined echo balances the endpoint loads and writes the signed contrast and coin into its collar. "
                "Write, reversal and unwrite reproduce the declared full-stock exchange on every checked column."
            ),
            status="verified",
            sources=(("Joined write and reversal", _JOINED + "README.md#write-and-transfer"),
                     ("Clocked lift", _CLOCK + "#declared-clock-and-exchange")),
        ),
        PremiseCheck(
            key="complete-construction",
            title="Bind the full construction to one record history",
            scope="Joined law across repair, current, transport and refinement.",
            reason=(
                "Specify the jointly allowed operations, source preparations, instruments and complete "
                "records in one exact-version contract. Carry each result through the corresponding source map."
            ),
            status="open",
            sources=(("Candidate selection protocol", _CANDIDATES), ("Premise audit", _AUDIT)),
        ),
    ),
    "repair": (
        PremiseCheck(
            key="intercell-agreement",
            title="Recover the same settled records for reversed request arrivals",
            scope="Joined internal and gateway wedge, 78 blank-collar two-unit inputs at fixed buffered slots.",
            reason=(
                "The fixed priority and fresh absolute-contrast-two guard give identical complete branch "
                "maps in either arrival order, with any untouched reference. A strict write lowers the sum "
                "of squared loads by two. A repeat is quiet and preserves the accepted collar."
            ),
            status="verified",
            sources=(("Complete intercell instrument", _HISTORY + "#full-intercell-instrument"),),
        ),
        PremiseCheck(
            key="fresh-contrast",
            title="Revalidate the signed contrast at commit",
            scope="Joined wedge, the tested stale-ready and intervening-flight schedules.",
            reason=(
                "The live write–unwrite comparison supplies the contrast used for the commit. After an "
                "internal flight the gateway reads zero and stays quiet. After a gateway flight it stays "
                "ready and the fresh write records −2 on the tested sharp history."
            ),
            status="verified",
            sources=(("Fresh and stale comparison", _HISTORY + "#full-intercell-instrument"),),
        ),
        PremiseCheck(
            key="flight-order",
            title="Reorder flight across the unmodified commit",
            scope="Joined wedge, the two tested schedules with the same booked flights.",
            reason=(
                "The commit keeps its collar address. The two schedules agree on the final payload, "
                "current and clock records and give different written seam flags with probability one. "
                "The protected address distinguishes the schedules exactly."
            ),
            status="obstruction",
            sources=(("Flight-order obstruction", _HISTORY + "#same-flights-and-final-stock-different-protected-record"),),
        ),
        PremiseCheck(
            key="disjoint-ready-seam-agreement",
            title="Agree across all three-seam service orders on the disjoint-ready domain",
            scope="Joined internal–gateway–internal path, the 2,375 columns with pairwise disjoint initially ready seams.",
            reason=(
                "Fresh guards and disjoint writes give the same full address-keyed branch maps in all six "
                "orders, with the chronological service log retained separately. A separate control reads "
                "both written collar phases after two outer commits."
            ),
            status="verified",
            sources=(("Full instrument comparison", _THREE_SEAMS + "#address-keyed-agreement"),),
        ),
        PremiseCheck(
            key="overlapping-write-order",
            title="Reorder conflicting strict writes with flight parked",
            scope="Joined internal–gateway–internal path, alternating double and vacant inputs.",
            reason=(
                "Freshly guarded writes at the two outer seams can commit twice. Servicing the ready "
                "middle seam first gives one commit. The settled stock and protected address flags "
                "distinguish the orders at matched elapsed exposure."
            ),
            status="obstruction",
            sources=(("Write-only obstruction", _THREE_SEAMS + "#write-order-obstruction"),),
        ),
        PremiseCheck(
            key="wider-consensus",
            title="Extend agreement to the wider repair schedule",
            scope="Joined law beyond the buffered intercell instrument.",
            reason=(
                "Specify the admissible flight and commit orders and the protected observations. Prove "
                "strict descent, the required overlap joins and consistent normal forms on those records."
            ),
            status="open",
            sources=(("Consensus premises", "model/evaluation/EVIDENCE.md#ft-confluence"),
                     ("Joined premise audit", _AUDIT)),
        ),
    ),
    "gauge": (
        PremiseCheck(
            key="programme-currents",
            title="Recover exactly twelve visible currents and Lie closure",
            scope="Joined prototype, successful returns on the declared two-bank programme.",
            reason=(
                "Joined exchange with oriented programme stocks gives opposite rank-one phases. "
                "The held-reference response has rank twelve and closes under brackets. The relative "
                "centre supplies one direction. Refusals are counted, with success 1/256 at the tested setting."
            ),
            status="verified",
            sources=(("Twelve-current proof", _PROGRAMME + "#twelve-booked-directions-and-lie-closure"),
                     ("Return and refusal records", _PROGRAMME + "#two-banks-at-one-elapsed-exposure")),
        ),
        PremiseCheck(
            key="programme-global-group",
            title="Resolve the Standard Model global lift",
            scope="Joined determinant-one programme words and the declared mixed-custody reference.",
            reason=(
                "The two phases balance the determinant exactly. A held rail resolves the finite "
                "fifth-root phase. The combined records distinguish the tested lift with kernel Z₆."
            ),
            status="verified",
            sources=(("Global lift and phase test", _PROGRAMME + "#does-the-global-group-survive-the-record-test"),),
        ),
        PremiseCheck(
            key="tied-gateway-appointment",
            title="Apply one common turn after protected repair and coherent gateway flight",
            scope="Joined internal-first repair, two coherent gateway rails and one tied programme site.",
            reason=(
                "The fixed swaps let both rails visit the same programme with the same setting. Returned "
                "streams recombine at the launch port, and the held weak read changes with the programme. "
                "Arming only one visit sends a quarter of successful stocks to the other rail. The accepted "
                "collar, clock and first refusals are retained."
            ),
            status="verified",
            sources=(("Tied and independently armed gateway comparisons", _JOINED + "TIED_APPOINTMENT.md"),),
        ),
        PremiseCheck(
            key="wider-current-menu",
            title="Bound the currents on all admitted port histories",
            scope="Joined current service composed with flight, custody and repair.",
            reason=(
                "Extend the protected two-rail construction to the full declared custody and rechart menu. "
                "Prove that the law enforces the tied setting and accounts for unavailable routes, all "
                "admitted coherent arrivals, and occupied loads outside the tested pair."
            ),
            status="open",
            sources=(("Reduced joint interface", _RECHART + "#two-fixed-bookings-and-one-tunable-programme"),
                     ("Protected two-rail construction", _JOINED + "TIED_APPOINTMENT.md"),
                     ("Expanded-menu controls", _JOINED + "README.md#complete-response-on-the-addressed-menu"),
                     ("Joined premise audit", _AUDIT)),
        ),
        PremiseCheck(
            key="custody-conditioned-currents",
            title="Keep twelve directions under independent custody bookings",
            scope="Joined one-load cell, two independently armable programme rounds and their matched handoffs.",
            reason=(
                "The first round acts on one launch location. The intervening swap lets the second round act "
                "on the other. With the same terminal clock and custody, held-reference reads distinguish two "
                "independent sets of twelve directions on this menu."
            ),
            status="obstruction",
            sources=(("Matched custody control", _JOINED + "CUSTODY_RESPONSE.md"),),
        ),
        PremiseCheck(
            key="booked-gateway-recharts",
            title="Carry all sixty proper recharts through a booked gateway",
            scope="Joined gateway (1,82), sharp source ports, declared programme bookings and successful returns.",
            reason=(
                "Two fixed vertex bookings generate every proper address map and both lifts using the same "
                "seam exchanges and code programme. A double half-turn returns every address and reverses "
                "the held colour/weak reference read, with refusals retained. Both fixed routes can avoid "
                "the written internal seam for every sharp starting address."
            ),
            status="verified",
            sources=(("Exact gateway protocol and closed return", _RECHART),
                     ("Two-booking reduction", _RECHART + "#two-fixed-bookings-and-one-tunable-programme")),
        ),
        PremiseCheck(
            key="overlap-recharts",
            title="Extend the booked recharts to the full overlap interface",
            scope="Joined law on all declared accepted overlap histories and refinements.",
            reason=(
                "Give the accepted history rules and show that interpretation and transports compose and "
                "commute with refinement. The same history interface must realize the proper rechartings "
                "and keep the complete port response at twelve."
            ),
            status="open",
            sources=(("Scoped gateway realization", _RECHART),
                     ("Finite response and overlap premises", "paper/tex_fragments/PREMISE_BASIS.tex")),
        ),
    ),
    "transport": (
        PremiseCheck(
            key="running-gateway-clock",
            title="Transfer the original code with a running clock",
            scope="Joined fourteen-level lifted exchange, one declared gateway and an untouched held reference.",
            reason=(
                "The full-stock π exchange carries the code and neutral hand. The independent hand term "
                "commutes with exchange and keeps advancing. The arrival and original-reference match "
                "both have weight one, and the two hand quadratures resolve the elapsed phase."
            ),
            status="verified",
            sources=(("Arrival, original reference and clock records", _CLOCK + "#what-the-observers-record"),),
        ),
        PremiseCheck(
            key="finite-pair-binding",
            title="Bound the first quiet read of a prepared pair",
            scope="Joined free two-load cell at coupling 8, with the stated initial pair and stocks.",
            reason=(
                "The squared contrast separates adjacent and separated load pairs in energy. "
                "The exchange bound gives first-read pair probability at least 65/81."
            ),
            status="verified",
            sources=(("One-cell binding bounds and reader", _JOINED + "README.md#one-cell-binding-for-mobile-payloads"),),
        ),
        PremiseCheck(
            key="physical-wave-transport",
            title="Establish free field propagation on the joined law",
            scope="The same emitted mode on independently ranged paths.",
            reason=(
                "Compare source and receiver phase, frequency, clock and range records. "
                "The propagation claim needs the corresponding mode and refinement implications."
            ),
            status="open",
            sources=(("Finite propagation premises", "Lean/Screen/LightSignalMaxwellComposition.lean"),),
        ),
    ),
    "identity": (
        PremiseCheck(
            key="carried-weak-parity",
            title="Read the weak-pair parity after handoff",
            scope="Joined intercell continuation, paired weak stocks and declared current programme.",
            reason=(
                "The strict write prepares a weak determinant. The gateway exchange carries one member, "
                "and the programme changes the jointly read weak parity on successful returns. Idle preserves "
                "the parity. Each arm's raw success weight is 1/256."
            ),
            status="verified",
            sources=(("Joint phase and weak parity records", _HISTORY + "#read-the-phase-and-current-after-handoff"),),
        ),
        PremiseCheck(
            key="mobile-defect-identity",
            title="Identify the same mobile defect by charge and physical spin",
            scope="Joined transported excitation on its declared physical whole-core action.",
            reason=(
                "Compare charge, chirality, physical full-turn spin and exchange on the same "
                "source, with the corresponding occupation and Gauss-sector premises."
            ),
            status="open",
            sources=(("Matter-sector premise audit", _AUDIT),
                     ("Occupation and spin obligations", "code/defect_particle_classes/PROOF.md")),
        ),
    ),
    "families": (
        PremiseCheck(
            key="independent-family-labels",
            title="Identify mobile families before fitting their masses",
            scope="Joined law, shared clock and momentum calibration with held-out masses.",
            reason=(
                "Obtain distinct interaction or decay records for the mobile families. "
                "Test whether their phase, rest energy or recoil readings fix the same family spectrum."
            ),
            status="open",
            sources=(("Candidate selection protocol", _CANDIDATES), ("Premise audit", _AUDIT)),
        ),
    ),
    "refinement": (
        PremiseCheck(
            key="rank-three-location-band",
            title="Recover the rank-three location band",
            scope="Joined all-open finite one-load cell, with the carried code.",
            reason=(
                "Fair-write occupation frequencies give the centered mean −L/2. The all-open native "
                "generator carries precisely the same rank-three slow location band."
            ),
            status="verified",
            sources=(("Occupation comparison and band proof", _JOINED + "README.md#rank-three-channel-from-the-occupation-records"),),
        ),
        PremiseCheck(
            key="physical-refinement",
            title="Connect the finite readouts to physical units and refinement",
            scope="Joined law on the claimed physical domain.",
            reason=(
                "Bind independent clock, rod and energy readings to a common metric and calibrated units. "
                "Carry the measured local antecedents, coupling and uncertainty through the applicable refinement theorem."
            ),
            status="open",
            sources=(("Physical refinement requirements", "docs/OPH_EXECUTABLE_HYPOTHESIS.md"),),
        ),
        PremiseCheck(
            key="local-information-projection",
            title="Attain the local projection for the shared bit",
            scope="Joined accepted overlap with the declared private-coin detector and its two public marginals.",
            reason=(
                "The accepted collar supplies the shared fair bit. The delivered weak pair and local fair coins "
                "give each observer mismatch probability one quarter. Both observed pair tables attain the "
                "minimum relative entropy for the declared uniform local references."
            ),
            status="verified",
            sources=(("Local minimizer and observer records", _PROJECTION + "#local-minimizer-and-joint-comparison"),),
        ),
        PremiseCheck(
            key="coarse-cover-injectivity",
            title="Identify the joint comparison from the two coarse marginals",
            scope="Joined detector with the cover restricted to the two public shared-bit/private-bit laws.",
            reason=(
                "Both decoder arms attain the same local projections. Their joint private readings agree "
                "with probabilities three quarters and one half. The cover therefore leaves the joint error "
                "rate undetermined."
            ),
            status="obstruction",
            sources=(("Coarse cover and joint comparison", _PROJECTION + "#local-minimizer-and-joint-comparison"),),
        ),
        PremiseCheck(
            key="information-projection",
            title="Derive the information projection for overlapping records",
            scope="Joined law with the full declared observer cover.",
            reason=(
                "Specify the jointly feasible shared records, reference measure and cover weights. "
                "Show that the same source implements the attained constrained optimiser."
            ),
            status="open",
            sources=(("Projection criterion", "model/evaluation/EVIDENCE.md#ft-projection"),
                     ("Joined premise audit", _AUDIT)),
        ),
    ),
    "review": (
        PremiseCheck(
            key="same-source-review",
            title="Review the complete premise chain and release scope",
            scope="One named law revision, observable domain and research route.",
            reason=(
                "Bind each exact witness and applicable uncertainty to that chain. A separate review must "
                "specify which deferred work is released. Smart and Showy remain on hold."
            ),
            status="open",
            sources=(("Joined premise audit", _AUDIT),
                     ("Evidence grades and premise closure", "docs/registers/README.md#statuses")),
        ),
    ),
}
