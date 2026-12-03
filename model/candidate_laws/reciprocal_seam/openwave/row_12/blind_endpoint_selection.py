"""Run the predeclared charge-balanced L202 booking panel as independent fresh local copies."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256, file_digest
import json
from pathlib import Path
import subprocess

import numpy as np

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..row_01.closed_cut.native import port_record

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
LDC = ROOT.parent / "large-defect-collider"
RUN = "level202-r7904"
ARCHIVE = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)
OUT = HERE / "blind-endpoint-selection.json"
PREDICTIONS = HERE / "blind-endpoint-predictions.json"
PREDICTIONS_SHA = "2fd3ac7d6e6b2e59bb1eb7dd7ad42e94bfb73a077bd3e941aed06d74231f4a4c"
PROTOCOL = "564b6613ab8d5586cf459fb80386f682db08cd23e2f214d6e7bb0a8c818c1e14"
REGISTRY = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
GEOMETRY = "5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413"


def require(ok, why):
    if not ok:
        raise ValueError(why)


def digest(content):
    return sha256(content).hexdigest()


def motif(key, local_edges):
    def order(purpose, items):
        return sorted(
            items,
            key=lambda i: (digest(f"ow12-blind-v1|{purpose}|{key}|{i}".encode()), i),
        )

    pivot = order("pivot", range(12))[0]
    neighbors = [v if u == pivot else u for u, v in local_edges if pivot in (u, v)]
    require(len(set(neighbors)) == 5, "Invalid local cell")
    colours = order("colour", neighbors)[:3]
    return {"lower_weak_port": pivot, "colour_ports": colours}


def charge(prep, port):
    if port == prep["lower_weak_port"]:
        return -3
    return int(port in prep["colour_ports"])


def select(archive, full_hash):
    require(
        digest((HERE / "blind_endpoint_protocol.md").read_bytes()) == PROTOCOL,
        "Changed protocol",
    )
    chart = gzip.decompress(
        (HERE / "submission_preparation/source/compact-cells.json.gz").read_bytes()
    )
    require(digest(chart) == GEOMETRY, "Wrong 12-port geometry")
    edges = json.loads(chart)["internal"]
    registry_file = archive / RUN / "manifest.json"
    audit = archive / "audits" / (RUN + "-defect-catalogue")
    subprocess.run(
        [
            "node",
            LDC / "tools/verify-discovery-register.mjs",
            RUN,
            audit,
            registry_file,
            audit,
        ],
        check=True,
        capture_output=True,
    )
    registry_bytes = registry_file.read_bytes()
    require(digest(registry_bytes) == REGISTRY, "Wrong run")
    reg = json.loads(registry_bytes)
    n = reg["owners"]
    inputs = {}

    def read(name, dtype, width):
        pin = reg["files"][f"{RUN}/material/{name}"]
        path = registry_file.parent / "material" / name
        require(
            path.stat().st_size == pin["bytes"] == np.dtype(dtype).itemsize * width * n,
            "Bad array size",
        )
        if full_hash:
            with path.open("rb") as stream:
                require(
                    file_digest(stream, "sha256").hexdigest() == pin["sha256"],
                    f"Wrong {name}",
                )
        inputs[name] = pin["sha256"]
        return np.memmap(path, dtype=dtype, mode="r").reshape(n, width)

    mat = read("rows.u8", "u1", 48)
    graph = read("neighbors.u32", "<u4", 3)
    rev = read("reverse.u8", "u1", 3)
    ports = read("ports.u8", "u1", 3)
    keys = read("keys.u64", "<u8", 1)
    core = read("core-mask.u8", "u1", 1)
    counts = Counter()
    bookings = []
    start = n // 2
    used = set()
    for a in range(start, start + 512):
        if mat[a, 22] != 1:
            counts["no_initiated_booking"] += 1
            continue
        s = int(mat[a, 23])
        require(s < 3, "Wrong booked slot")
        b = int(graph[a, s])
        t = int(rev[a, s])
        require(
            b < n and t < 3 and graph[b, t] == a and rev[b, t] == s,
            "Broken mutual chart",
        )
        require(
            (mat[a, 7] >> s) & 1 and (mat[b, 7] >> t) & 1, "Unenrolled registered gate"
        )
        if not (np.all(mat[a, :2] == 1) and np.all(mat[b, :2] == 1)):
            counts["not_two_retained_singles"] += 1
            continue
        rows = {a, b, *map(int, graph[a]), *map(int, graph[b])}
        if not all(i < n and core[i, 0] for i in rows):
            counts["incomplete_core_perimeters"] += 1
            continue
        # This is an enrollment integrity check. Neither historical detector bit
        # decides eligibility, stock placement or any prospective prediction.
        raw, corrected = map(int, mat[a, 31:33])
        require(
            raw in (0, 1)
            and corrected in (0, 1)
            and int(mat[b, 37 + t]) == 8 + 2 * raw + corrected,
            "Source and receiving mouth disagree on the archived booking",
        )
        require(not used.intersection({a, b}), "Overlapping native reservations")
        used.update({a, b})
        counts["admitted"] += 1

        def owner(r, selected_slot):
            gates = []
            for u in range(3):
                peer, back = int(graph[r, u]), int(rev[r, u])
                require(
                    graph[peer, back] == r and rev[peer, back] == u,
                    "Broken boundary slot",
                )
                gates.append([int(ports[r, u]), peer, int(ports[peer, back])])
            key = int(keys[r, 0])
            return {
                "row": r,
                "key": key,
                "slot": selected_slot,
                "gate_port": int(ports[r, selected_slot]),
                "gateways": gates,
                **motif(key, edges),
            }

        left = owner(a, s)
        right = owner(b, t)
        q_a, q_b = [charge(o, o["gate_port"]) for o in (left, right)]
        bookings.append(
            {
                "source": left,
                "receiver": right,
                "gate_charges_thirds": [q_a, q_b],
                "predicted_receiver_change_thirds": q_a - q_b,
            }
        )
    require(sum(counts.values()) == 512, "Source denominator changed")
    return {
        "run": RUN,
        "release": reg["release"],
        "native_manifest_sha256": REGISTRY,
        "signed_discovery_sha256": digest((audit / "discovery.json").read_bytes()),
        "input_sha256": inputs,
        "protocol_sha256": PROTOCOL,
        "cell_geometry_sha256": GEOMETRY,
        "source_window_inclusive": [start, start + 511],
        "screen": dict(sorted(counts.items())),
        "local_icosahedron_edges": edges,
        "admissions": bookings,
    }


def replay(row, local_edges):
    owners = [row["source"], row["receiver"]]
    links = set()
    initial = {}
    matter = {}
    homes = []
    for o in owners:
        r = o["row"]
        nodes = {(r, p) for p in range(12)}
        homes.append(nodes)
        links.update(((r, p), (r, q)) for p, q in local_edges)
        for p, peer, q in o["gateways"]:
            links.add(tuple(sorted(((r, p), (peer, q)))))
        for v in nodes:
            matter[v] = {0: 4, -3: 5, 1: 1}[charge(o, v[1])]
        for p in o["colour_ports"]:
            initial[(r, p), (r, o["lower_weak_port"])] = 1
    a, b = [(o["row"], o["gate_port"]) for o in owners]
    field = ElectricField(links, initial)

    def stock_charge(v):
        return CHARGE_THIRDS[matter.get(v, 0)]

    def balanced():
        return all(q == stock_charge(v) for v, q in field.divergence().items())

    def cuts():
        readings = []
        for region in (*homes, homes[0] | homes[1]):
            electrodes = field.boundary(region)
            outward = [int(port_record(q)) for _, _, q in electrodes]
            require(
                all(port_record(field.read(v, u)) == -q for u, v, q in electrodes),
                "Peer meter disagrees",
            )
            require(
                sum(outward)
                == field.enclosed(region)
                == sum(stock_charge(v) for v in region),
                "Perimeter, native enclosure and material charge disagree",
            )
            readings.append(outward)
        require(
            list(map(len, readings)) == [3, 3, 4],
            "Incomplete native triangle or joint cut",
        )
        return readings

    require(balanced(), "Initial field not absolutely balanced")
    before = cuts()
    require(
        all(value == 0 for cut in before for value in cut), "Nonblank opening perimeter"
    )
    original = [matter[a], matter[b]]
    snapshots = [field.read(*key) for key in sorted(links)]
    (quiet,) = repair_terms(*original, field.read(a, b))
    require(
        (quiet.left, quiet.right) == tuple(original),
        "Primary retained-stock control changed",
    )
    field.apply_term(a, b, quiet)
    require(
        balanced()
        and cuts() == before
        and snapshots == [field.read(*key) for key in sorted(links)],
        "Ordinary-repair blank differs",
    )

    # A parked copy has identical inputs and no joint update. The disconnected
    # control moves identical stocks while its field retains all opening values.
    term = swap_term(*original, field.read(a, b))
    matter[a], matter[b] = term.left, term.right
    mutant_failed = not balanced()
    field.apply_term(a, b, term)
    require(balanced(), "Coupled update violated local Gauss balance")
    after = cuts()
    expected = row["predicted_receiver_change_thirds"]
    require(
        [sum(c) for c in after] == [-expected, expected, 0],
        "Held-out sign or quantity differs",
    )
    require(
        mutant_failed == (expected != 0), "Disconnected control classification changed"
    )
    require(
        all(field.read(*edge) == q for edge, q in initial.items()),
        "Internal reference changed",
    )
    inverse = swap_term(matter[a], matter[b], field.read(a, b))
    field.apply_term(a, b, inverse)
    matter[a], matter[b] = inverse.left, inverse.right
    require(
        balanced()
        and cuts() == before
        and [matter[a], matter[b]] == original
        and [field.read(*key) for key in sorted(links)] == snapshots,
        "Inverse failed",
    )
    return {
        "outward_cut_electrodes_thirds": after,
        "coupled_receiver_change_thirds": sum(after[1]),
        "disconnected_copy_fails_balance": mutant_failed,
    }


def perform(panel):
    require(
        digest(PREDICTIONS.read_bytes()) == PREDICTIONS_SHA
        and json.loads(PREDICTIONS.read_bytes()) == panel,
        "Prospective matter predictions differ; inspect the input before unblinding",
    )
    edges = panel["local_icosahedron_edges"]
    for booking in panel["admissions"]:
        booking["observations"] = replay(booking, edges)
    cases = Counter(
        r["observations"]["coupled_receiver_change_thirds"] for r in panel["admissions"]
    )
    panel["predictions_sha256"] = PREDICTIONS_SHA
    panel["admissions"] = [
        {
            "source_row": r["source"]["row"],
            "receiver_row": r["receiver"]["row"],
            **r["observations"],
        }
        for r in panel["admissions"]
    ]
    del panel["local_icosahedron_edges"]
    panel["receiver_histogram_thirds"] = {str(k): v for k, v in sorted(cases.items())}
    panel["stages"] = (
        "Absolute fresh balanced motifs, ordinary primary blank, parked blank, full booked exchange, inverse. Each source pair uses independent copies and only its one archived gate."
    )
    panel["controls"] = (
        "The separated matter swap without its link update breaks local Gauss balance precisely on the nonzero charge-contrast bookings. Equal-charge swaps are genuine nulls for this pointer."
    )
    panel["scope"] = (
        "The chemistry-blind reservation selects which prepared mouth transfers. The balanced twelve-port motif is supplied, its colour labels have separate held references, and the archived scheduler is replayed. This tests neither an autonomous bound pair nor absolute fields in the original archive."
    )
    return panel


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--archive", type=Path, default=ARCHIVE)
    arg.add_argument("--hash-inputs", action="store_true")
    mode = arg.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--predict-only", type=Path)
    args = arg.parse_args()
    panel = select(args.archive, args.hash_inputs)
    if args.predict_only:
        args.predict_only.write_text(json.dumps(panel, indent=2) + "\n")
        print(panel["screen"])
    else:
        result = perform(panel)
        if args.verify:
            require(json.loads(OUT.read_bytes()) == result, "Deposited result differs")
        else:
            OUT.write_text(json.dumps(result, indent=2) + "\n")
        print(result["screen"], result["receiver_histogram_thirds"])
