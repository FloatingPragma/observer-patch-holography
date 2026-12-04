"""Reconstruct the observer chart around the first registered fractional booking."""

import argparse
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

from ...engine import observer_journal
from ..receipts import matches
from ..row_04.phase_domain import enrolled_hexagons, require


HERE = Path(__file__).resolve().parent
MANIFEST_SHA256 = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
CAMERA_SHA256 = "bceccd83ecd7e06fe87eea021d729814c8659970ba8254d75c7b3b2455182a81"
COHORT_SHA256 = "7b4ca23d0f8b8244ce49d021c0a852a86fe9aa9bb59cd341fc93be45186815bd"
MISSING = -128


@dataclass(frozen=True)
class Owner:
    offset: int
    ring: int
    material: tuple
    electric: tuple


@dataclass(frozen=True)
class Chart:
    radius: int
    donor: int
    home: int
    stationary: int
    rows: dict
    owners: tuple
    rings: dict
    edges: tuple
    primary: dict
    slots: dict
    neighbors: dict
    faces: tuple
    refused: tuple
    booked_delta: int
    journal_distance: dict
    exterior_certified: frozenset
    seal_version: int


def pinned(path, digest):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == digest, f"Different source file {path.name}")
    return json.loads(raw)


def load_chart(radius=12):
    """Induce a closed camera on geometric rings around the independently selected donor."""
    data = pinned(HERE / "source-chart.json", CAMERA_SHA256)
    cohort = pinned(HERE.parent / "row_12/neutral-reference-cuts.json", COHORT_SHA256)
    manifest = pinned(HERE.parents[1] / "runs/level202-r7904/manifest.json", MANIFEST_SHA256)
    require(data["manifest_sha256"] == cohort["native_manifest_sha256"] == MANIFEST_SHA256
            and data["run"] == cohort["run"] == manifest["run"]
            and data["release"] == cohort["release"] == manifest["release"], "Different source release")
    require(isinstance(radius, int) and 1 <= radius <= data["radius"], "Radius outside the deposited camera")
    first = cohort["cases"][0]
    donor, home, stationary = data["donor"], data["home"], data["stationary"]
    require(donor == first["one_third_donor"] and home == first["neutral_home"], "Different opening booking")
    rows = {p: Owner(offset, ring, tuple(material), tuple(electric))
            for p, offset, ring, material, electric in data["rows"] if ring <= radius}
    owners = tuple(sorted(rows))
    indices = {p: i for i, p in enumerate(owners)}
    rings = {p: r.ring for p, r in rows.items()}
    require(rings[donor] == 0 and rings[home] == 1, "The aperture is off the registered source")
    neighbors = {p: set() for p in rows}
    slots = {p: set() for p in rows}
    ports = [[] for _ in owners]
    primary, port_number, refused = {}, {}, []
    booked_delta = None
    for a, b, sa, sb, ma, mb, rank, wa, wb in data["gateways"]:
        if a not in rows or b not in rows:
            continue
        ea, eb = rows[a].electric, rows[b].electric
        require(a < b and abs(rings[a] - rings[b]) <= 1 and sa not in slots[a] and sb not in slots[b]
                and sa in range(3) and sb in range(3), "Inconsistent local ports")
        require(wb == ((wa & 240) | (wa & 3) << 2 | (wa >> 2 & 3)), "Unpaired material service")
        slots[a].add(sa)
        slots[b].add(sb)
        if rank is None:
            require(wa >> 4 == 3 and ea[sa] == eb[sb] == MISSING, "Refused seam has a field reading")
            refused.append((a, b))
            continue
        require(rank > 0 and wa >> 4 in (0, 1) and ea[sa] != MISSING and ea[sa] == -eb[sb],
                "Enrolled seam lacks matching signed readings")
        primary[a, b] = ea[sa]
        port_number[a, b], port_number[b, a] = sa, sb
        neighbors[a].add(b)
        neighbors[b].add(a)
        ports[indices[a]].append((sa, indices[b]))
        ports[indices[b]].append((sb, indices[a]))
        require((ea[7] == sa) == (eb[7] == sb), "Unpaired booking")
        if ea[7] == sa:
            require(ea[3] == -eb[3] and ea[3] == ea[sa] + eb[6] - ea[6]
                    and ea[4] == ea[sa] == -eb[4], "Unmatched outward exchange or inverse")
        if (a, b) == (home, donor):
            require((sa, sb, ma, mb, rank) == (1, 0, 8, 10, 7)
                    and ea[7] == sa and eb[7] == sb
                    and ea[5:7] == (0, 0) and eb[5:7] == (1, 1)
                    and rows[home].material == rows[donor].material == (1, 1, 1, 255),
                    "Opening is not the booked retained colour entering its neutral home")
            booked_delta = ea[3] - ea[sa]
    require(booked_delta == 1, "Wrong opening current in thirds")
    require(all(len(slots[p]) == 3 for p in owners if rings[p] < radius),
            "Missing physical neighbor inside the aperture")
    journal = observer_journal(ports, [rows[p].material[0] for p in owners], indices[donor])
    distance = {donor: 0}
    for record in journal["versions"]:
        for batch in record["deliveries"]:
            for index, value in batch["readings"]:
                p = owners[index]
                require(p not in distance and value == rows[p].material[0], "Duplicated or changed journal origin")
                distance[p] = record["version"]
    # Leaving R takes R+1 contacts; returning to geometric ring r then takes at least R+1-r.
    certified = frozenset(p for p, elapsed in distance.items() if elapsed <= 2 * (radius + 1) - rings[p])
    return Chart(radius, donor, home, stationary, rows, owners, rings, tuple(sorted(primary)), primary, port_number,
                 neighbors, tuple(enrolled_hexagons(neighbors)), tuple(refused), booked_delta, distance,
                 certified, journal["seal_version"])


def booking_bank(chart):
    """Predict retained-stock transfers from initial charges and score reciprocal booked receipts."""
    earlier = pinned(HERE.parent / "row_12/neutral-reference-cuts.json", COHORT_SHA256)
    original = {(c["neutral_home"], c["one_third_donor"]) for c in earlier["cases"]}
    bookings, retained, records = 0, 0, []
    impulses = Counter()
    for a, b in chart.edges:
        left, right = chart.rows[a], chart.rows[b]
        sa, sb = chart.slots[a, b], chart.slots[b, a]
        if left.electric[7] != sa:
            continue
        bookings += 1
        if not (left.material == right.material == (1, 1, 1, 255)):
            continue
        retained += 1
        qa, qb = left.electric[5], right.electric[5]
        inputs = (qb - qa, qa - qb)
        actual = (left.electric[3] - left.electric[sa], right.electric[3] - right.electric[sb])
        require((left.electric[6], right.electric[6]) == (qa, qb) and actual == inputs
                and left.electric[4] == left.electric[sa] and right.electric[4] == right.electric[sb],
                "The independently predicted forward or returned charge disagrees with the source")
        impulses[inputs[0]] += 1
        if {qa, qb} == {0, 1}:
            home, donor = (a, b) if qa == 0 else (b, a)
            measured = chart.rows[home].electric
            records.append({"donor": donor, "home": home, "in_row12_cohort": (home, donor) in original,
                            "home_primary_forward_return_thirds": [measured[chart.slots[home, donor]],
                                                                  measured[3], measured[4]]})
    return {"two_ended_bookings": bookings,
            "booked_endpoints_with_peer_outside": sum(r.electric[7] != MISSING for r in chart.rows.values()) - 2*bookings,
            "retained_single_pairs": retained,
            "signed_impulse_thirds_at_lower_index": {str(q): n for q, n in sorted(impulses.items())},
            "neutral_colour_bookings": records}


def report():
    panels = []
    for radius in (4, 8, 12, 16, 24):
        chart = load_chart(radius)
        histogram = {str(t): count for t, count in sorted(Counter(chart.journal_distance.values()).items())}
        panels.append({"radius": radius, "owners": len(chart.owners), "enrolled": len(chart.edges),
                       "refused": len(chart.refused), "hexagons": len(chart.faces),
                       "reached": len(chart.journal_distance), "seal_version": chart.seal_version,
                       "certified_distances": len(chart.exterior_certified), "arrival_versions": histogram})
    return {"camera_sha256": CAMERA_SHA256, "cohort_sha256": COHORT_SHA256, "panels": panels,
            "outer_camera": booking_bank(chart)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = report()
    if args.verify:
        require(matches(HERE / "source-observations.json", output), "Different source and journal readings")
        print("Verified five journal apertures and every complete retained-stock booking on the outer chart.")
    else:
        print(json.dumps(output, indent=2))
