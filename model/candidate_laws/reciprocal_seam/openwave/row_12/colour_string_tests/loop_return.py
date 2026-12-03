"""Compare closed colour transport beside and around the registered fractional delivery."""

import argparse
from collections import deque
from hashlib import sha256
import json
from math import ceil, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.replay import CELL_SEAMS

from ....electric import repair_terms, swap_term
from ....coupled.gauge.pointed_chart import AmbiguousFrame, choose_frame, inv, mul
from ....particles.standard_model.quark_channels import ANGLE, sheet
from ..archived_gate_comparison import EXPECTED_MANIFEST, RELEASE, RUN, check
from ..blind_winding import ARCHIVE, Chart
from ..bare_chart_holonomy import chart_operators, oriented_cell_frames

HERE = Path(__file__).resolve().parent
HOME_ROW, DONOR = 48006002, 48006004
SHOTS = 65536
PROTOCOL = {
    "source": "First complete previously registered neutral-to-colour booking, home 48006002, donor 48006004.",
    "geometry": "Take both faces adjacent to the booked gateway and the enclosing boundary of the two endpoint stars, grown across abstained boundary edges. Walk each in both senses. Start the incident walks at the booked home mouth and the exterior walk at the earliest boundary owner; within each owner use the lexicographically first shortest internal-port route for the fixed positive face orientation, and reverse that identical route for the other arm.",
    "reader": "A colour stock entangled with a held conjugate reference reports singlet return. Two independent Ramsey banks read real and imaginary parts of the trace-normalized closed transport relative to the parked original, with identical final ancillary records. A coherent route selector and unmarked pilots are commissioned.",
    "settings": "Native idle swaps after arrival, locally prepositioned no-delivery tag with idle swaps, positive and negative supplied colour-centre phase, noncentral supplied colour rotation, and deliberate which-way marking.",
    "active_chart_settings": "In separate banks, replay only registered granted chart words, all geometrically eligible sibling factors, or every uniquely pointed local chart. Outside each declared mask explicitly schedule idle swaps. Match the travel-arm clock by parking the reference clock for the same pulse word durations. Compare source and blank on identical masks.",
    "seed": 2026120367,
    "shots_per_independent_bank": SHOTS,
    "family_error": 0.01,
}


def internal_path(start, end):
    graph = [set() for _ in range(12)]
    for a, b in CELL_SEAMS:
        graph[a].add(b)
        graph[b].add(a)
    queue = deque([[start]])
    visited = {start}
    while queue:
        path = queue.popleft()
        if path[-1] == end:
            return path
        for port in sorted(graph[path[-1]] - visited):
            visited.add(port)
            queue.append([*path, port])
    raise ValueError("Disconnected twelve-port cell")


def inputs(archive):
    chart = Chart(archive, EXPECTED_MANIFEST)
    manifest = json.loads((archive / "manifest.json").read_bytes())
    check(manifest["release"] == RELEASE and manifest["run"] == RUN, "Wrong slice")
    arrays = dict(chart.arrays)
    for name, dtype, width in [
        ("rows.u8", "u1", 48),
        ("ports.u8", "u1", 3),
        ("electric.i8", "i1", 8),
    ]:
        data = archive / "material" / name
        check(
            data.stat().st_size == manifest["files"][f"{RUN}/material/{name}"]["bytes"],
            "Changed layout",
        )
        arrays[name] = np.memmap(data, mode="r", dtype=dtype).reshape(-1, width)
    receipt_bytes = (HERE.parent / "neutral-reference-cuts.json").read_bytes()
    receipt = json.loads(receipt_bytes)
    check(
        receipt["native_manifest_sha256"] == EXPECTED_MANIFEST, "Wrong electric witness"
    )
    case = next(c for c in receipt["cases"] if c["neutral_home"] == HOME_ROW)
    check(
        case["one_third_donor"] == DONOR
        and case["one_home_cut"]["summed_thirds"] == [0, 1, 0],
        "Wrong winding",
    )
    for item in case["one_home_cut"]["ordered_crossings"]:
        row, slot = item["inner"]
        peer, rev = chart.follow(row, slot)
        check([peer, rev] == item["outer"], "Bad reciprocal contour")
        for end, port, name in [
            (row, slot, "outward_thirds"),
            (peer, rev, "facing_thirds"),
        ]:
            e = arrays["electric.i8"][end]
            values = (
                [int(e[port]), int(e[3]), int(e[4])]
                if e[7] == port
                else [int(e[port])] * 3
            )
            check(values == item[name], "Archived perimeter copies disagree")
    return chart, arrays, manifest, sha256(receipt_bytes).hexdigest()


def material_faces(chart, arrays):
    rows, ports, electric = (
        arrays[name] for name in ("rows.u8", "ports.u8", "electric.i8")
    )
    home_slot = int(rows[HOME_ROW, 23])
    donor, back_slot = chart.follow(HOME_ROW, home_slot)
    check(
        (donor, home_slot, back_slot, rows[HOME_ROW, 22:25].tolist())
        == (DONOR, 1, 0, [1, 1, 30]),
        "Missing ballot",
    )

    def boundary(faces):
        return {
            (row, slot)
            for face in faces
            for row, slot in face
            if chart.face(*chart.follow(row, slot)) not in faces
        }

    stars = {chart.face(owner, s) for owner in (HOME_ROW, DONOR) for s in range(3)}
    opening = boundary(stars)
    unavailable = sorted((r, s) for r, s in opening if rows[r, 4 + s] >> 4 == 3)
    expanded = stars | {chart.face(*chart.follow(r, s)) for r, s in unavailable}
    ring_slots = dict(boundary(expanded))
    check(
        len(ring_slots) == len(boundary(expanded))
        and not ({HOME_ROW, DONOR} & ring_slots.keys()),
        "Outer boundary overlaps an endpoint or branches",
    )
    start = min(ring_slots)
    walk = []
    here = start
    while here not in {r for r, s in walk}:
        slot = ring_slots[here]
        walk.append((here, slot))
        here = chart.follow(here, slot)[0]
    check(len(walk) == len(ring_slots) and here == start, "Outer ring failed to close")
    result = []
    for face in (chart.face(HOME_ROW, home_slot), chart.face(donor, back_slot), walk):
        surrounds_both = face is walk
        dock_owner = start if surrounds_both else HOME_ROW
        offset = next(i for i, (r, _) in enumerate(face) if r == dock_owner)
        face = list(face[offset:] + face[:offset])
        hops = []
        for i, (r, slot) in enumerate(face):
            peer, back = chart.follow(r, slot)
            check(peer == face[(i + 1) % len(face)][0], "Bad face order")
            x, y = rows[r], rows[peer]
            status, facing = int(x[4 + slot]), int(y[4 + back])
            check(
                status >> 4 == facing >> 4
                and status >> 4 in (0, 1)
                and (status & 3) == (facing >> 2 & 3)
                and (facing & 3) == (status >> 2 & 3),
                "Primary comparison unavailable",
            )
            check(
                x[7] & 1 << slot and y[7] & 1 << back, "A route edge was never enrolled"
            )
            booked = (
                int(x[24])
                if x[22] == 1 and x[23] == slot
                else int(y[24]) ^ 1
                if y[22] == 1 and y[23] == back
                else None
            )
            hops.append(
                dict(
                    owner=r,
                    slot=slot,
                    mouth=int(ports[r, slot]),
                    peer=peer,
                    back=back,
                    arrival_mouth=int(ports[peer, back]),
                    primary_word=status,
                    facing_primary_word=facing,
                    signed_booked_chart_if_measured=booked,
                )
            )
        # Lift the owner walk to actual external mouth transfers and interior cell links.
        lifted = []
        for i, hop in enumerate(hops):
            r = hop["owner"]
            enter = hops[i - 1]["arrival_mouth"]
            lifted.extend([(r, p) for p in internal_path(enter, hop["mouth"])])
        initial = (
            (dock_owner, hops[0]["mouth"])
            if surrounds_both
            else (HOME_ROW, int(ports[HOME_ROW, home_slot]))
        )
        dock = lifted.index(initial)
        lifted = lifted[dock:] + lifted[:dock]
        check(len(set(lifted)) == len(lifted), "Port loop retraces itself")
        next_port = (
            None
            if surrounds_both
            else next(
                p
                for p in range(12)
                if (DONOR, p) not in lifted
                and tuple(sorted((p, int(ports[DONOR, back_slot])))) in CELL_SEAMS
            )
        )

        # On the archived forward copy, determine whether the first tagged hop into each
        # *original owner stock* would leave a which-way electric change. Interior spare
        # port occupations were never archived, hence no original port-by-port replay.
        def outgoing_charge(r):
            e = electric[r]
            s = int(e[7])
            if s < 0:
                return int(e[6])
            partner, _ = chart.follow(r, s)
            return int(electric[partner, 6])

        charges = [outgoing_charge(hop["owner"]) for hop in hops]
        check(
            outgoing_charge(HOME_ROW) == 1 and outgoing_charge(DONOR) == 0,
            "Wrong charged branch",
        )
        injection_edge = (
            [lifted[0], lifted[1]] if surrounds_both else [(HOME_ROW, 8), (DONOR, 10)]
        )
        result.append(
            dict(
                kind="encloses_both" if surrounds_both else "incident_face",
                canonical_injection_edge=injection_edge,
                owner_hops=hops,
                lifted_ports=lifted,
                donor_spare=next_port,
                first_boundary_unavailable=unavailable if surrounds_both else [],
                enclosed_face_count=len(expanded) if surrounds_both else 1,
                forward_archived_owner_charges_thirds=charges,
                grant_edges=sum(
                    hop["signed_booked_chart_if_measured"] is not None for hop in hops
                ),
            )
        )
    return result


def compile_colour(angles):
    gates, *_ = sheet()
    generators = (gates - gates.conj().transpose(0, 2, 1)) / (2j * np.sin(ANGLE))
    desired = np.diag([*angles, 0, 0])
    basis = np.concatenate(
        (generators.real.reshape(12, -1), generators.imag.reshape(12, -1)), axis=1
    ).T
    weights, *_ = np.linalg.lstsq(
        basis, np.r_[desired.real.ravel(), desired.imag.ravel()], rcond=None
    )
    check(
        np.max(abs(np.einsum("p,pij->ij", weights, generators) - desired)) < 1e-12,
        "Unreachable control",
    )
    single = np.eye(5, dtype=complex)
    slices = 256
    half = [
        expm(1j * w * g / (2 * slices))
        for w, g in zip(weights, generators, strict=True)
    ]
    for g in [*half, *half[::-1]]:
        single = single @ g
    implemented = np.linalg.matrix_power(single, slices)
    error = np.linalg.norm(implemented - expm(1j * desired), 2)
    check(
        error < 0.001 and np.linalg.norm(implemented[:3, 3:]) < 1e-10,
        "Calibration error",
    )
    return implemented[:3, :3], dict(
        angles=angles,
        half_step_weights=weights.tolist(),
        symmetric_steps=slices,
        # Round the conservative upper bound outwards. Different valid SciPy
        # matrix-exponential/SVD implementations disagree below this resolution.
        operator_error_bound=ceil((float(error) + 1e-12) * 1e12) / 1e12,
    )


def matched_environment(face, sense, comparison):
    route = list(face["lifted_ports"])
    if sense == -1:
        route = [route[0], *route[:0:-1]]
    start = route[0]
    donor = (DONOR, 10)
    spare = (DONOR, face["donor_spare"]) if face["donor_spare"] is not None else None
    winding = []
    for tag in (1, 2, 3):
        stocks = dict.fromkeys(route, 1)
        if face["kind"] == "encloses_both":
            # Outer probe never visits the tagged source, donor or parked partner.
            # Identical enclosed preparation is retained with its original grant run or withheld.
            shifts = []
            for enclosed_colour in (1, 2, 3):
                source_operation = (
                    swap_term(4, enclosed_colour)
                    if comparison == "native_transfer"
                    else repair_terms(4, enclosed_colour)[0]
                )
                shifts.append(source_operation.flux)
            check(len(set(shifts)) == 1, "Inside tag colour affected the source flux")
            w = shifts[0]
            stocks[start] = tag
        else:
            stocks[spare] = 1
            if comparison == "native_transfer":
                stocks[start], stocks[donor] = 4, tag
                birth = swap_term(stocks[start], stocks[donor])
                stocks[start], stocks[donor] = birth.left, birth.right
                w = birth.flux
            else:
                # Locally prepositioned identical tag, absent booked transfer. This uses
                # different starting custody and leaves the differential external winding at 0.
                stocks[start], stocks[donor], w = tag, 4, 0
            # The same internal donor stow precedes both coherent arms. It preserves
            # the entire donor's total matter and exterior flux.
            parking = swap_term(stocks[donor], stocks[spare])
            stocks[donor], stocks[spare] = parking.left, parking.right
            check(stocks[spare] == 4 and parking.flux == 1, "Neutral stow failed")
        winding.append(w)
        before = stocks.copy()
        marker = start
        for a, b in zip(route, route[1:] + route[:1], strict=True):
            good = a[0] == b[0] and tuple(sorted((a[1], b[1]))) in CELL_SEAMS
            if not good:
                good = any(
                    {a, b}
                    == {(s["owner"], s["mouth"]), (s["peer"], s["arrival_mouth"])}
                    for s in face["owner_hops"]
                )
            check(good and marker == a, "Wrong local route or moving origin")
            (quiet,) = repair_terms(stocks[a], stocks[b])
            check(
                quiet.amplitude == 1 and quiet.collar is None and quiet.flux == 0,
                "Pilot primary changed",
            )
            step = swap_term(stocks[a], stocks[b])
            check(
                step.amplitude == 1 and step.flux == 0,
                "Route created a distinguishing register",
            )
            stocks[a], stocks[b] = step.left, step.right
            marker = b
        check(
            marker == start and stocks == before,
            "Spectator/tag permutation distinguishable",
        )
    check(len(set(winding)) == 1, "Colour labels changed winding")
    return winding[0], route


def rounded(z):
    return [round(float(z.real), 12), round(float(z.imag), 12)]


def chart_register():
    register = HERE.parents[2] / "coupled/gauge/atomic-rechart.json"
    data = json.loads(register.read_bytes())["port_maps_and_native_word_witnesses"]
    oriented = [np.array(m.evalf(), dtype=float).T for m in oriented_cell_frames()]
    oriented = [m / np.linalg.norm(m, axis=1)[:, None] for m in oriented]
    charts = chart_operators(oriented, data)
    check(
        data[15]["map"][8] == 10
        and np.linalg.norm(charts[31][0] @ charts[30][0] - np.eye(3)) < 1e-12,
        "Deposited home→donor chart or its inverse changed",
    )
    rotations = [col for col, _ in charts]
    group = [tuple(entry["map"]) for entry in data]
    for p, g in enumerate(group):
        check(
            np.linalg.norm((oriented[0] @ rotations[2 * p].T) - oriented[0][list(g)])
            < 1e-12
            and np.linalg.norm(rotations[2 * p + 1] @ rotations[2 * p] - np.eye(3))
            < 1e-12,
            "A material chart word or reverse differs from its proper frame",
        )
    return group, rotations, sha256(register.read_bytes()).hexdigest()


def chart_schedule(hops, arrays, group):
    """Resolve each current pointed gateway and its actual sibling/booking provenance."""
    schedule = []
    for h in hops:
        a, b = h["owner"], h["peer"]
        keys = [int(arrays["keys.u64"][r, 0]) for r in (a, b)]
        mouth_triples = [arrays["ports.u8"][r].astype(int).tolist() for r in (a, b)]
        try:
            sx, sy = (
                choose_frame(group, triple, mouth)
                for triple, mouth in zip(
                    mouth_triples, (h["mouth"], h["arrival_mouth"]), strict=True
                )
            )
        except AmbiguousFrame:
            label = None
        else:
            ascending = keys[0] < keys[1]
            fa, fb = (sx, sy) if ascending else (sy, sx)
            label = 2 * group.index(mul(inv(fb), fa)) + int(not ascending)
            check(
                mul(inv(sy), sx)[h["mouth"]] == h["arrival_mouth"],
                "Bad pointed gateway",
            )
        key_a, key_b = keys

        def sibling_target(key):
            return (key & ~3) + (0 if key % 4 == 3 else 3)

        sibling_directions = [
            sibling_target(key_a) == key_b,
            sibling_target(key_b) == key_a,
        ]
        booked = h["signed_booked_chart_if_measured"]
        check(
            booked is None or (booked == label and any(sibling_directions)),
            "Signed native ballot differs from independently pointed chart",
        )
        schedule.append(
            dict(
                owners=[a, b],
                mouth_triples=mouth_triples,
                selected_mouths=[h["mouth"], h["arrival_mouth"]],
                pointed_signed_word=label,
                sibling_source_directions=sibling_directions,
                booked_signed_word=booked,
            )
        )
    return schedule


def read_banks(amplitude, rng, radius, visibility=1):
    observed = visibility * amplitude
    ps = np.clip(
        [(1 + observed.real) / 2, (1 + observed.imag) / 2, abs(amplitude) ** 2], 0, 1
    )
    counts = rng.binomial(SHOTS, ps)
    check(
        np.all(abs(counts / SHOTS - ps) <= radius),
        "Known control outside simultaneous bound",
    )
    measured = (2 * counts[0] / SHOTS - 1) + 1j * (2 * counts[1] / SHOTS - 1)
    return dict(
        predicted_XY=rounded(observed),
        predicted_singlet_probability=round(float(ps[2]), 12),
        plus_clicks_XY_and_singlet=counts.tolist(),
        measured_XY=rounded(measured),
    )


def material_product(route, operations):
    product = np.eye(3)
    for a, b in zip(route, route[1:] + route[:1], strict=True):
        forward = operations.get((a[0], b[0]))
        reverse = operations.get((b[0], a[0]))
        if forward is not None:
            product = forward @ product
        elif reverse is not None:
            product = reverse.conj().T @ product
    return product


def active_charts(faces, arrays, group, rotations, centre):
    rng = np.random.default_rng(PROTOCOL["seed"] + 1)
    settings = ("deposited_grants", "sibling_geometry", "direct_pointed_geometry")
    radius = sqrt(
        np.log(2 * 3 * len(faces) * 2 * 2 * len(settings) / PROTOCOL["family_error"])
        / (2 * SHOTS)
    )
    circuits = []
    visibility_controls = []
    calibration_radius = sqrt(
        np.log(2 * 3 * 2 * 3 / PROTOCOL["family_error"]) / (2 * SHOTS)
    )
    calibration_rng = np.random.default_rng(PROTOCOL["seed"] + 2)
    for face in faces:
        schedule = chart_schedule(face["owner_hops"], arrays, group)
        controls = []
        for setting in settings:
            words = []
            for hop in schedule:
                selected = (
                    setting == "direct_pointed_geometry"
                    or (
                        setting == "sibling_geometry"
                        and any(hop["sibling_source_directions"])
                    )
                    or (
                        setting == "deposited_grants"
                        and hop["booked_signed_word"] is not None
                    )
                )
                check(
                    not selected or hop["pointed_signed_word"] is not None,
                    "An ambiguous frame prevents this declared chart comparison",
                )
                words.append(hop["pointed_signed_word"] if selected else None)
            # All interior-port hops use explicitly registered idle full swaps. Apply an
            # active word only to the tagged colour in the transit arm, at each external
            # mouth entering the selected chart. Equal-charge spectators remain identical.
            operations = {
                (h["owner"], h["peer"]): rotations[w]
                for h, w in zip(face["owner_hops"], words, strict=True)
                if w is not None
            }
            directions = []
            clockwise = None
            for sense in (1, -1):
                records = []
                source_matrix = None
                blank = (
                    "source_withheld"
                    if face["kind"] == "encloses_both"
                    else "prepositioned_zero_transfer"
                )
                for prep in ("native_transfer", blank):
                    winding, route = matched_environment(face, sense, prep)
                    product = material_product(route, operations)
                    check(
                        np.linalg.norm(product.conj().T @ product - np.eye(3)) < 1e-12,
                        "A chart word mixed charge sectors or lost normalization",
                    )
                    if source_matrix is None:
                        source_matrix = product
                    records.append(
                        dict(
                            preparation=prep,
                            opening_winding_thirds=winding,
                            **read_banks(np.trace(product) / 3, rng, radius),
                        )
                    )
                if clockwise is None:
                    clockwise = product
                else:
                    check(
                        np.linalg.norm(product - clockwise.conj().T) < 1e-12,
                        "Reversed words failed to invert",
                    )
                delta = np.trace(source_matrix - product) / 3
                difference = (
                    np.asarray(records[0]["measured_XY"]) - records[1]["measured_XY"]
                )
                directions.append(
                    dict(
                        sense=sense,
                        samples=records,
                        source_minus_blank_XY=rounded(delta),
                        measured_source_minus_blank_XY=np.round(
                            difference, 12
                        ).tolist(),
                    )
                )
                if face["kind"] == "encloses_both" and setting == "deposited_grants":
                    # The most attenuated absolute return has |tr(W)/3|=1/3. Install one
                    # known centre word at the first canonical external probe gate; use
                    # the adjoint of the entire link when the instrument walks in reverse.
                    hk = face["owner_hops"][0]
                    edge = hk["owner"], hk["peer"]
                    for sign, pulse in (
                        (0, np.eye(3)),
                        (1, centre),
                        (-1, centre.conj().T),
                    ):
                        marked = dict(operations)
                        marked[edge] = pulse @ operations.get(edge, np.eye(3))
                        amplitude = np.trace(material_product(route, marked)) / 3
                        ideal = (
                            np.trace(product)
                            / 3
                            * np.exp(sense * sign * 2j * np.pi / 3)
                        )
                        check(
                            abs(amplitude - ideal) < 0.001,
                            "Low-visibility centre calibration changed sign",
                        )
                        visibility_controls.append(
                            dict(
                                sense=sense,
                                imposed_centre_sign=sign,
                                **read_banks(
                                    amplitude, calibration_rng, calibration_radius
                                ),
                            )
                        )
            controls.append(
                dict(
                    setting=setting,
                    canonical_signed_words_or_commissioned_idle=words,
                    directions=directions,
                )
            )
        circuits.append(dict(hop_frames=schedule, controls=controls))
    return dict(
        circuits=circuits,
        plans=list(settings),
        seed=PROTOCOL["seed"] + 1,
        simultaneous_sampling_radius_probability=round(radius, 10),
        simultaneous_sampling_radius_XY=round(2 * radius, 10),
        simultaneous_sampling_radius_difference_XY=round(4 * radius, 10),
        attenuated_ring_controls=dict(
            seed=PROTOCOL["seed"] + 2,
            settings=visibility_controls,
            simultaneous_sampling_radius_XY=round(2 * calibration_radius, 10),
        ),
        scope="The signed sibling chart pulse changes the raw material tag. An unexposed local frame relabeling cancels on a closed path. The production source delivered no complete active loop. The third plan directly reselects the unique local pointed chart at each boundary, including cross-parent edges. Local reselection is an explicitly supplied operation and gives no unobserved coarse inherited chart or historical booking. Pulse schedules, pilot occupations and elapsed clocks agree across source/blank replicas. The coherent route/park banks require equal final apparatus records.",
    )


def ordered_return(route, edge, calibrator, chart):
    """Re-express a physical transfer in fixed local observer frames, then compare at the launch."""
    eye = np.eye(3)
    # Put the measured geometry rotation at the peer of the calibration gateway. This is a change of
    # reader coordinates on that entire owner, not a new pulse inserted only on one traversal.
    frame_owner = edge[1][0]
    product = eye
    for a, b in zip(route, route[1:] + route[:1], strict=True):
        link = (
            calibrator
            if [a, b] == edge
            else calibrator.conj().T
            if [b, a] == edge
            else eye
        )
        fa = chart if a[0] == frame_owner else eye
        fb = chart if b[0] == frame_owner else eye
        product = (fb @ link @ fa.conj().T) @ product
    f0 = chart if route[0][0] == frame_owner else eye
    return f0.conj().T @ product @ f0


def run(archive):
    chart, arrays, manifest, perimeter_digest = inputs(archive)
    faces = material_faces(chart, arrays)
    eye = np.eye(3)
    group, rotations, chart_digest = chart_register()
    local_chart = rotations[30]
    plus, centre_recipe = compile_colour([2 * np.pi / 3, 2 * np.pi / 3, -4 * np.pi / 3])
    test, noncentral_recipe = compile_colour([np.pi / 2, -np.pi / 2, 0])
    choices = {
        "idle": eye,
        "imposed_plus_centre": plus,
        "imposed_minus_centre": plus.conj().T,
        "imposed_noncentral": test,
    }
    rng = np.random.default_rng(PROTOCOL["seed"])
    # Three banks for each closed circuit, two directions, two source preparations and five controls.
    radius = sqrt(
        np.log(2 * 3 * len(faces) * 2 * 2 * 5 / PROTOCOL["family_error"]) / (2 * SHOTS)
    )
    samples = []
    for idx, face in enumerate(faces):
        for direction in [1, -1]:
            basis_inputs = []
            for preparation in [
                "native_transfer",
                "source_withheld"
                if face["kind"] == "encloses_both"
                else "prepositioned_zero_transfer",
            ]:
                winding, route = matched_environment(face, direction, preparation)
                basis_inputs.append(winding)
                # The physical instrument applies a supplied calibration when the probe
                # crosses the named external calibration seam, and its inverse in reverse.
                oriented = any(
                    [u, v] == face["canonical_injection_edge"]
                    for u, v in zip(route, route[1:] + route[:1], strict=True)
                )
                for name, U in list(choices.items()) + [("which_way_marked", eye)]:
                    W = ordered_return(
                        route, face["canonical_injection_edge"], U, local_chart
                    )
                    check(
                        np.linalg.norm(W - (U if oriented else U.conj().T)) < 1e-12,
                        "A consistent local change of colour coordinates altered the return",
                    )
                    amplitude = np.trace(W) / 3
                    visibility = 0 if name == "which_way_marked" else 1
                    samples.append(
                        dict(
                            face=idx,
                            direction=direction,
                            along_canonical_injection_edge=oriented,
                            preparation=preparation,
                            exterior_opening_winding_thirds=winding,
                            control=name,
                            **read_banks(amplitude, rng, radius, visibility),
                        )
                    )
            check(basis_inputs == [1, 0], "Source/control winding indistinguishable")
    return dict(
        schema="oph.rs.closed-colour-return.v1",
        release=RELEASE,
        run=RUN,
        native_manifest_sha256=EXPECTED_MANIFEST,
        native_array_sha256={
            k: manifest["files"][f"{RUN}/material/{k}"]["sha256"]
            for k in sorted(arrays)
        },
        neutral_reference_cut_sha256=perimeter_digest,
        protocol=PROTOCOL,
        local_chart_check=dict(
            register_sha256=chart_digest,
            signed_chart=30,
            inverse=31,
            fully_recharted_return_equals_common_frame=True,
            one_sided_chart_if_applied_as_a_pulse_XY=rounded(np.trace(local_chart) / 3),
        ),
        units="All electric pointers and signed changes in thirds of the electric unit. X and Y are 2P(plus)−1.",
        faces=faces,
        samples=samples,
        active_chart_transport=active_charts(faces, arrays, group, rotations, plus),
        collider_calibrations=dict(centre=centre_recipe, noncentral=noncentral_recipe),
        simultaneous_sampling_radius_probability=round(radius, 10),
        simultaneous_sampling_radius_XY=round(2 * radius, 10),
        scope=[
            "The outer circuit encloses both endpoint stars, avoids both endpoints and uses separate pure pilots. Moving the outside probe leaves the interior stocks and source winding intact. A centre-insensitive net result may also arise from enclosing opposite centre fluxes. This geometry cannot resolve a single signed end.",
            "The two incident material circuits run along enrolled native face edges beside the transferred gateway. The closed electric contour runs on the dual graph and crosses the gateway. An owner-material walk cannot separate adjacent endpoints while avoiding both. These probe circuits do not implement colour transport on that dual contour.",
            "Both ring senses and internal shortest paths are commissioned in separate replicas. The deposited run booked isolated sibling pairs and did not carry a coherent tag around either complete circuit. The original landing and reciprocal winding are archival; subsequent port occupations and interference counts are simulated on matched preparations.",
            "Stock transfers within the twelve-port cells and across external gateways use the registered idle full swap. A booked terminal raw chart and an idle electric exchange are different acquired instruments. No signed chart word was invented for ordinary primary edges.",
            "In the balanced-pilot interferometer the delivered tag is the original donor's conditional colour on this replica, entangled with a held conjugate reference. Other route pilots are identical pure red, with no independent colour reference or origin label available to a detector. The neutral at the donor mouth is swapped to an off-route spare before splitting the two arms. That internal stow changes no exterior pointer. Added pilots change the original total port inventory; the source measurement in this apparatus is the same signed perimeter *change*, not a new archival absolute charge.",
            "The coherent control performs the scheduled swaps in one branch and parks in the other; clocks and booking schedule are common and no irreversible gate-use pointer identifies the active branch. Independent sharp checks of individual hops are made on other copies. A distinguishing record destroys the phase quadratures; singlet return alone cannot distinguish any uniform centre phase.",
            "In the original sharp forward branch the donor was neutral. On a material traversal through that resident stock the difference in electric writes alone would mark the moving branch. The archive contains neither this tour nor phase quadratures. The prepositioned comparison supplies the same tag at the dock and a different opening custody; it is a zero-transfer comparison at matching post-stow occupations.",
            "A null constrains the registered idle material-swap channel on these fixed geometries. It does not constrain a different colour operator, unmeasured dual transport or collective histories beyond this aperture.",
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.archive)
    raw = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    path = HERE / "loop-return.json"
    if args.verify:
        check(path.read_text() == raw, "Replay differed")
    else:
        path.write_text(raw)
    print(
        "Faces, lifted lengths and observed booking counts:",
        [
            (len(f["owner_hops"]), len(f["lifted_ports"]), f["grant_edges"])
            for f in result["faces"]
        ],
    )
    for name in (
        "idle",
        "imposed_plus_centre",
        "imposed_minus_centre",
        "imposed_noncentral",
        "which_way_marked",
    ):
        w = next(
            s
            for s in result["samples"]
            if s["face"] == 0
            and s["direction"] == 1
            and s["preparation"] == "native_transfer"
            and s["control"] == name
        )
        print(
            name,
            w["predicted_XY"],
            w["measured_XY"],
            w["predicted_singlet_probability"],
        )
