"""Two readings of Level 202 ancestry and the four-clock restriction."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, pi, sqrt
from pathlib import Path
from runpy import run_path

from ..beacon_observation import measure as beacon
from ..comoving_echo.shared_order import measure as history
from ..read_beacon_evidence import unwrap_clicks
from .star import bound, volume

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LDC = HERE.parents[6] / "large-defect-collider"
HOME = 1597151118
STATIONS = (HOME, 1597151106, 1597151119, 1597151113)


def need(ok, why):
    if not ok:
        raise ValueError(why)


def mounted(archive, ball, station):
    """Repeat the v16 aperture and both directions of 64 spoke transfers."""
    for cut in history.st.MANIFESTS:
        row = history.st.mounted_rows(archive, int(cut.split("-r")[1]))
        enroll = beacon.enrolled_graph(row)
        owners = {u for u, *_ in ball["enrolled_owners"]}
        for u, load, slots in ball["enrolled_owners"]:
            need(int(row(u)[1][0]) == load, "Home load")
            inside = {i: v for i, v in enroll(u).items() if v in owners}
            need(inside == dict(slots), "Ball enrollment")
        chart = {u: beacon.local_readings(u, row, enroll) for u in STATIONS}
        for edge in station["direct_seams"]:
            v = edge["source_key_offset"]
            for u, w, name, slot in (
                (HOME, v, "center", "central_native_slot"),
                (v, HOME, "source", "source_native_slot"),
            ):
                records = beacon.transfers(chart[u], chart[w], edge[slot])
                need(records[0] == list(range(1, 65)), f"{name} contact")
                key = "source_to_center" if u == HOME else "center_to_source"
                need(records[1] == edge["confirmed_facts_" + key], "Fact count")


def orders(raw, ball, ldc):
    """Rebuild both in the same ball. Cross-check actual credited paths with LDC."""
    view = json.loads(raw)
    events = [tuple(x) for x in view["events_owner_offset_and_version"]]
    edges = view["covers_earlier_later_indices"]
    n, versions, m = run_path(str(ldc))["order_of"](view)
    need(n == len(events) == 1951 and len(edges) == 5878, "Past size")
    graph, parents = history.history({"sampled": ball["enrolled_owners"]})
    orders = []
    for mode in ("credited", "all_consultations"):
        links = history.past((HOME, 16), mode, parents)
        orders.append(history.closure(links))
        if mode == "credited":
            index = {e: i for i, e in enumerate(events)}
            pairs = {(index[x], index[y]) for y, prev in links.items() for x in prev}
            need(
                set(events) == set(links) and pairs == set(map(tuple, edges)), "Parents"
            )
            for i, v in enumerate(events):
                need(versions[i] == v[1], "Version")
                need(
                    all(m[i][k] for k in (index[q] for q in orders[0][v] - {v})),
                    "Collider closure",
                )
            need(
                sum(map(sum, m)) == 2 * sum(len(q) - 1 for q in orders[0].values()),
                "Collider count",
            )
    need(all(p <= orders[1][e] for e, p in orders[0].items()), "Consulted ancestry")
    return graph, orders


def windows(events, order):
    """Two arithmetic triples. Both outside pairs have a forward path."""
    tested = 0
    misses = []
    for b, end in events:
        for a, stop in order[b, end]:
            if a == b or (a, stop) not in events:
                continue
            for i in range(1, stop // 2 + 1):
                for j in range(1, end // 2 + 1):
                    if (a, stop - 2 * i) not in order[b, end - 2 * j]:
                        continue
                    tested += 1
                    if (a, stop - i) not in order[b, end - j]:
                        misses.append((end, a, b, stop - 2 * i, i, end - 2 * j, j))
    return tested, sorted(misses)


def witness(case, order):
    _, a, b, start, i, first, j = case
    pairs = []
    for k in range(3):
        x, y = (a, start + k * i), (b, first + k * j)
        pairs.append(
            [
                x,
                y,
                sorted(
                    (f for f in order[y] if x in order[f]), key=lambda q: (q[1], q[0])
                ),
            ]
        )
    return pairs


def four(graph, charts, data):
    seen = set(STATIONS)
    need(set(graph[HOME].values()) == seen - {HOME}, "Spokes")
    need(
        all(set(graph[v].values()) & seen == {HOME} for v in STATIONS[1:]), "Leaf slots"
    )
    contacts = []
    for e in data["direct_seams"]:
        u = e["source_key_offset"]
        need(graph[HOME][e["central_native_slot"]] == u, "Spoke slot")
        for k in ("center", "source"):
            need(
                e["productive_contact_versions_at_" + k] == list(range(1, 65)), "Spoke"
            )
        contacts.append(
            [
                u,
                e["confirmed_facts_source_to_center"],
                e["confirmed_facts_center_to_source"],
            ]
        )
    need([r[0] for r in contacts] == list(STATIONS[1:]), "Owners")
    panel = data["passive_instrument"]
    eps = panel["simultaneous_99_percent_per_phase_error_radians"]
    maxima = []
    for p in panel["clock_panels"]:
        hand = unwrap_clicks(p["clicks"], panel["independent_copies_per_quadrature"])
        pulse = p["pulses_per_commit"]
        residual = max(
            abs(t - pulse * i * pi * (5 - sqrt(5)) / 12) for i, t in enumerate(hand)
        )
        need(len(hand) == 65 and residual < eps, "Hand calibration")
        maxima.append([p["key_offset"], pulse, round(residual, 10)])
    need({r[0] for r in maxima if r[1] == 1} == seen, "Matched hands")
    windows = []
    for first, last in ((0, 8), (1, 15), (0, 64)):
        marks = list(product(range(first, last + 1), STATIONS))
        ordered = 0
        for (i, x), (j, y) in combinations(marks, 2):
            d = 0 if x == y else 1 if HOME in (x, y) else 2
            related = j - i >= d
            if j <= 15:
                need(
                    all(((x, i) in chart[y, j]) == related for chart in charts),
                    "Induced comparison",
                )
            ordered += related
        windows.append(
            {
                "first": first,
                "last": last,
                "marks": len(marks),
                "pairs": comb(len(marks), 2),
                "ordered": ordered,
                "free_clock_inference": bound((last - first) // 2),
            }
        )
    return {
        "station_to_home_and_back_facts": contacts,
        "single_stamp_error": eps,
        "station_duty_and_maximum_residual": maxima,
        "windows": windows,
    }


def run(ldc=LDC, archive=None):
    hashes = {}

    def read(path):
        payload = path.read_bytes()
        hashes[str(path.relative_to(ROOT))] = sha256(payload).hexdigest()
        return payload

    def get(path):
        return json.loads(read(path))

    tool = ldc / "science/causal_charts/largest_margin.py"
    hashes["ldc/causal_charts/largest_margin.py"] = sha256(
        tool.read_bytes()
    ).hexdigest()
    read(HERE / "DESIGN.md")
    index = get(ROOT / "runs/manifest.json")
    need(index["release"] == "20261203-electric-seams-v1", "Release")
    raw = gzip.decompress(read(history.ORDER))
    prior = get(history.ORDER.with_name("observer-past.json"))
    need(sha256(raw).hexdigest() == prior["order_uncompressed_json_sha256"], "Digest")
    ball = get(HERE.parent / "level202-v16-enrolled-ball.json")
    data = get(HERE.parent / "beacon_observation/results.json")
    phases = get(ROOT / "cosmology/beacon-clock-audit.json")
    need(
        all(data[k] == phases[k] for k in ("direct_seams", "passive_instrument")),
        "Beacon panels",
    )
    need(
        data["archive"]["journal_sha256"]
        == ball["journal_file_sha256"]
        == prior["archive_sha256"],
        "Journal",
    )
    need(data["archive"]["material_sha256"] == prior["material_sha256"], "Cut")
    if archive:
        mounted(archive, ball, data)
    graph, charts = orders(raw, ball, tool)
    credited, consulted = charts
    events = set(credited)
    count, gaps = windows(events, credited)
    all_count, extra = windows(events, consulted)
    need(not extra and gaps, "Different readers")
    first = gaps[0]
    latest = first[2], first[0]
    tips = {
        str(u): min(j for y, j in events if y == u and latest in credited[y, j])
        for u in STATIONS
    }
    n = {}
    for u in STATIONS:
        n[str(u)] = [
            [sum((u, 1) in order[e] for e in order[u, 1 + t]) - 2 for t in (4, 8)]
            for order in charts
        ]
    return {
        "release": index["release"],
        "manifests_sha256": history.st.MANIFESTS,
        "inputs": hashes,
        "past_sizes": list(map(len, charts)),
        "credited_windows": count,
        "credited_misses": len(gaps),
        "credited_misses_by_last_record": dict(
            sorted(Counter(x[0] for x in gaps).items())
        ),
        "consulted_windows_on_same_events": all_count,
        "consulted_misses": len(extra),
        "first_credited": witness(first, credited),
        "first_consulted": witness(first, consulted),
        "witness_first_received_by": tips,
        "four_clocks": four(graph, charts, data),
        "interior_4_8_credited_then_consulted": n,
        "volume": volume(n[str(HOME)]),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--ldc", type=Path, default=LDC)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    out = run(args.ldc, args.archive)
    text = json.dumps(out, indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.create:
        with dest.open("x") as f:
            f.write(text)
    need(dest.read_text() == text, "Reading mismatch")
    print(
        out["credited_windows"],
        out["credited_misses"],
        out["four_clocks"]["windows"][-1],
    )
