"""Electric-field control on the ten native faces around the booked one-third transfer."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ....electric import ElectricField, swap_term
from ..archived_gate_comparison import ARCHIVE, EXPECTED_MANIFEST, HERE, RUN, check
from ..blind_winding import Chart, edge, incidence


DIRECTORY = Path(__file__).resolve().parent
PACKET = DIRECTORY / "electric-separation.json"
MAX_HOPS = 5
PROTOCOL = (
    "Use the already registered ten-face aperture and the first booked neutral-to-colour witness. "
    "Keep every destination at one to five enrolled hops that has a shortest path starting with "
    "the original transfer. Break ties in native row order. Compare the routed field contrast, "
    "one unit of source-free evolution at h=1/6, and its minimum squared reading at fixed divergence."
)


def paths(start, neighbours, first=None):
    opening = (start,) if first is None else (start, first)
    queue = deque([opening])
    seen = set(opening)
    answer = {}
    while queue:
        route = queue.popleft()
        answer[route[-1]] = route
        for peer in sorted(neighbours[route[-1]]):
            if peer not in seen:
                seen.add(peer)
                queue.append((*route, peer))
    return answer


def routed_field(route, label, edges, faces):
    field = ElectricField(edges, faces=faces)
    stocks = {site: 4 for site in route}
    stocks[route[0]] = label

    def transfer(a, b):
        term = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right

    legs = list(zip(route, route[1:]))
    for a, b in legs:
        transfer(a, b)
    check(stocks[route[-1]] == label, "Outgoing stock custody failed")
    signed = [field.read(a, b) for a, b in edges]
    for a, b in reversed(legs):
        transfer(b, a)
    check(
        stocks[route[0]] == label and all(field.read(a, b) == 0 for a, b in edges),
        "Inverse did not restore both stock and field",
    )
    return sp.Matrix(signed)


def run(archive):
    forecast = json.loads((HERE / "blind-winding-prediction.json").read_bytes())[
        "witnesses"
    ]["fractional"]
    gains, donor = forecast["source_row"], forecast["receiver_row"]
    chart = Chart(archive / RUN, EXPECTED_MANIFEST)
    faces = chart.prepare(gains, donor, forecast["source_slot"])["face_apertures"][-1]
    check(
        faces == forecast["face_apertures"][-1],
        "Ten-face chart disagrees with its original deposit",
    )
    archive_cut = json.loads((HERE / "neutral-reference-cuts.json").read_bytes())
    first_cut = archive_cut["cases"][0]
    check(
        archive_cut["native_manifest_sha256"] == EXPECTED_MANIFEST
        and (gains, donor) == (first_cut["neutral_home"], first_cut["one_third_donor"])
        and first_cut["one_home_cut"]["summed_thirds"] == [0, 1, 0],
        "Wrong original marked transfer",
    )
    edges = sorted(
        {edge(a, b) for face in faces for a, b in zip(face, face[1:] + face[:1])}
    )
    owners = sorted({r for pair in edges for r in pair})
    positions = {owner: i for i, owner in enumerate(owners)}
    enrolled = defaultdict(set)
    divergence = sp.zeros(len(owners), len(edges))
    masks = np.memmap(archive / RUN / "material/rows.u8", "u1", mode="r").reshape(
        -1, 48
    )
    for index, (a, b) in enumerate(edges):
        slot = list(chart.graph[a]).index(b)
        peer, back = chart.follow(a, slot)
        check(peer == b, "Misdirected face edge")
        if (int(masks[a, 7]) >> slot) & (int(masks[b, 7]) >> back) & 1:
            enrolled[a].add(b)
            enrolled[b].add(a)
        divergence[positions[a], index] = 1
        divergence[positions[b], index] = -1

    face_matrix = sp.Matrix(incidence(edges, faces).tolist())
    check(
        divergence * face_matrix == sp.zeros(len(owners), len(faces)),
        "A face failed to close",
    )
    check(
        face_matrix.rank() == len(edges) - divergence.rank() == len(faces),
        "Aperture has an untested independent circulation",
    )
    remove_circulation = (
        face_matrix * (face_matrix.T * face_matrix).inv() * face_matrix.T
    )
    reduced = divergence[:-1, :]
    green = (reduced * reduced.T).inv()
    full = paths(donor, enrolled)
    through_booking = paths(donor, enrolled, gains)
    readings = []
    for mobile, route in sorted(
        through_booking.items(), key=lambda case: (len(case[1]), case[0])
    ):
        hops = len(route) - 1
        if not 1 <= hops <= MAX_HOPS or len(full[mobile]) != len(route):
            continue
        opening = routed_field(route, 1, edges, faces)
        for label, multiple in ((2, 1), (3, 1), (4, 0), (5, -3)):
            check(
                routed_field(route, label, edges, faces) == multiple * opening,
                "Equal-charge, neutral or whole-unit calibration failed",
            )
        source = divergence * opening
        check(
            source[positions[donor]] == -1
            and source[positions[mobile]] == 1
            and sum(abs(x) for x in source) == 2,
            "Wrong endpoint difference",
        )
        static = opening - remove_circulation * opening
        check(
            static == reduced.T * green * source[:-1, :],
            "Independent node-potential minimum differs",
        )
        check(
            divergence * static == source
            and face_matrix.T * static == sp.zeros(len(faces), 1),
            "Minimum lost endpoint balance or retained curl",
        )
        dynamic = ElectricField(
            edges, dict(zip(edges, map(Fraction, opening))), faces=faces
        )
        hold = ElectricField(
            edges, dict(zip(edges, map(Fraction, static))), faces=faces
        )
        for _ in range(6):
            dynamic.step(Fraction(1, 6))
            hold.step(Fraction(1, 6))
        final = sp.Matrix([dynamic.read(a, b) for a, b in edges])
        check(
            sp.Matrix([hold.read(a, b) for a, b in edges]) == static
            and divergence * final == source,
            "Free-face comparison failed",
        )
        for _ in range(6):
            dynamic.step(Fraction(1, 6), inverse=True)
        check(
            sp.Matrix([dynamic.read(a, b) for a, b in edges]) == opening,
            "Free-face inverse failed",
        )
        check(
            opening.dot(opening) == hops
            and (final - static).dot(final - static)
            == final.dot(final) - static.dot(static),
            "Squared seam reading or minimum certificate differs",
        )
        readings.append(
            dict(
                receiver=mobile,
                enrolled_route=list(route),
                hops=hops,
                routed_square_sum=str(opening.dot(opening)),
                minimum_square_sum=str(static.dot(static)),
                free_square_sum_at_one=str(final.dot(final)),
                routed_pointers=list(map(str, opening)),
                minimum_pointers=list(map(str, static)),
                free_pointers_at_one=list(map(str, final)),
            )
        )
    check(
        {x["hops"] for x in readings} == set(range(1, MAX_HOPS + 1)),
        "Missing comparison distance",
    )
    return dict(
        run=RUN,
        release=archive.parent.name,
        native_manifest_sha256=EXPECTED_MANIFEST,
        protocol=PROTOCOL,
        opening_gateway=[donor, gains],
        edges=edges,
        faces=faces,
        enrolled_edges=sum(map(len, enrolled.values())) // 2,
        cases=readings,
        calibration="Squared electric difference in units of (e/3)^2, summed over one copy of each seam. "
        "All three colour labels coincide; a neutral label gives zero, a whole-unit label gives nine times the square.",
        scope="The first exchange is the native gateway. Later bookings, neutral reference stocks, active faces and "
        "boundary are commissioned. Distances count shortest mutually enrolled hops on this chart. The minimum is a "
        "stationary controlled comparison at fixed divergence, not a relaxation achieved from the routed preparation. "
        "The squared electric readings are not measurements of the thermodynamic work of separating two quarks.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    report = run(args.archive)
    content = json.dumps(report, indent=2) + "\n"
    if args.verify:
        check(PACKET.read_text() == content, "Deposited readings changed")
    else:
        PACKET.write_text(content)
    print(
        len(report["cases"]),
        "endpoint placements",
        sha256(content.encode()).hexdigest(),
    )
    for d in range(1, MAX_HOPS + 1):
        values = [
            float(Fraction(c["minimum_square_sum"]))
            for c in report["cases"]
            if c["hops"] == d
        ]
        print(d, len(values), min(values), max(values))
