"""Read three signed Level 202 windows. Use only the terminal material cohorts."""

import argparse
from collections import Counter
from contextlib import closing
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
from struct import Struct
import sys

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam") / RELEASE / "observations"
KEY = "c9f7d5fb871e0321a733c506cce96db2e141b76dc46e6e98a62dd48b0c8ccd0c"
DISCOVERY = "1751d044ba39a9c3abea913957030860387c67f8bcbe1935c89bd6c0f5c9e0b9"
RUN_HASH = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
CONTRACT = "47142f2e53356f9c666491bf70c4db7a6f43ec3b7bd517f56237e36fa0317cb8"
FRAME = "e84de46ad683e722cade9bac1bf97a3ac47f719b0994b022da370e11850b981d"
# Sorted range digests from the Collider observer directory. See TERMINAL.md.
RANGES = "cb0e5442f727517076f6410c5a8fc9c9298c40baf3d368f2d3bff4979be00b96"
BLOCK = 32768
FORMATS = {
    "core-mask.u8": "B",
    "keys.u64": "<Q",
    "neighbors.u32": "<3I",
    "ports.u8": "3B",
    "reverse.u8": "3B",
    "rows.u8": "48B",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def checked(data, digest):
    require(sha256(data).hexdigest() == digest, f"SHA-256 mismatch, expected {digest}")
    return data


def pulse_groups():
    checked((LAW.parents[1] / "experiments/joined_seam/current_epoch.py").read_bytes(), FRAME)
    sys.path.insert(0, str(LAW.parents[2]))
    try:
        from model.experiments.joined_seam.current_epoch import oriented_cell_frames
    finally:
        sys.path.pop(0)

    weak = oriented_cell_frames()[1]
    trials = json.loads(checked((LAW / "coupled/table-contract.json").read_bytes(), CONTRACT))["trials"]
    require(trials[0] == [] and trials[75] == [[4, 1], [7, 1]], "Pulse words")
    pairs = {}
    for i, word in enumerate(trials):
        if len(word) == 2:
            (a, s), (b, t) = word
            if s == t == 1 and weak[:, a] == -weak[:, b]:
                pairs[i] = [a, b]
    require(75 in pairs and len(pairs) == 12, "Weak antipodes")
    return pairs


def read_windows(root):
    folder = root / "audits" / (RUN + "-defect-catalogue")
    record = checked((folder / "discovery.json").read_bytes(), DISCOVERY)
    Ed25519PublicKey.from_public_bytes(bytes.fromhex(KEY)).verify(
        (folder / "discovery.ed25519").read_bytes(), record
    )
    cert = json.loads(record)
    require(
        (cert["release"], cert["run"], cert["native_manifest_sha256"]) == (RELEASE, RUN, RUN_HASH),
        "Acquisition",
    )
    run = json.loads(checked((root / RUN / "manifest.json").read_bytes(), RUN_HASH))
    checked((LAW / "coupled/coupled_run.cpp").read_bytes(), run["native_kernel_sha256"])
    product = cert["products"]["catalogue"]
    path = root / product["path"]
    catalogue = json.loads(checked(path.read_bytes(), product["sha256"]))
    require(catalogue["source_hashes"]["registry_sha256"] == RUN_HASH, "Catalogue run")
    windows, events = [], []
    parts = catalogue["parts"]
    for index in (0, (len(parts) - 1) // 2, len(parts) - 1):
        part = parts[index]
        packed = checked((path.parent / part["file"]).read_bytes(), part["compressed_sha256"])
        with closing(sqlite3.connect(":memory:")) as db:
            db.deserialize(checked(gzip.decompress(packed), part["sha256"]))
            total, z = db.execute("SELECT count(*), sum(active_axis='Z') FROM deliveries").fetchone()
            db.row_factory = sqlite3.Row
            rows = db.execute(
                """SELECT * FROM deliveries WHERE active_axis='Z' AND partner_axis='Z'
                   ORDER BY component_id, source_row"""
            ).fetchall()
            events.extend(rows)
            windows.append(
                dict(
                    index=index,
                    deliveries=total,
                    active_z=z,
                    joint_z=len(rows),
                    compressed_sha256=part["compressed_sha256"],
                    sha256=part["sha256"],
                )
            )
    return run, product["sha256"], windows, events


def read_ranges(root, run, indices):
    blocks = sorted({i // BLOCK for i in indices})
    digest = sha256()
    arrays = {}
    for name, fmt in sorted(FORMATS.items()):
        record = Struct(fmt)
        size = record.size * BLOCK
        relative = f"{RUN}/material/{name}"
        file = root / relative
        require(file.stat().st_size == run["files"][relative]["bytes"], name)
        chunks = {}
        with file.open("rb") as f:
            for i in blocks:
                f.seek(i * size)
                chunks[i] = f.read(size)
                digest.update(f"{name} {i} {sha256(chunks[i]).hexdigest()}\n".encode())
        arrays[name] = {
            i: record.unpack_from(chunks[i // BLOCK], (i % BLOCK) * record.size) for i in indices
        }
    require(digest.hexdigest() == RANGES, "Native range digest")
    return arrays, blocks


def decode(word):
    """Return inferred incoming and observed outgoing bits under the Z convention."""
    require(0 <= word < 4, "Missing or invalid joint Z")
    return 1 - (word >> 1), word & 1


def inferred_birth_change(load, word):
    """A conditional prediction in thirds from the held sign and the declared dictionary."""
    require(load in (0, 2), "Expected a strict source")
    before = 0 if load == 0 else -3
    return 3 * (decode(word)[0] - 1) - before


def copies(raw, corrected, held, receiver):
    require(held == (2, (raw >> 1) + 2 * (corrected >> 1)), "Held copy")
    require(receiver == 16 + 2 * (raw & 1) + (corrected & 1), "Receiver copy")


def observe(event, data):
    rows = [event[k + "_row"] for k in ("source", "partner", "receiver")]
    offsets = [event[k + "_offset"] for k in ("source", "partner", "receiver")]
    a, h, r = rows
    A, H, R = [data["rows.u8"][i] for i in rows]
    require(
        len(set(rows)) == 3
        and all(data["core-mask.u8"][i] == (1,) and data["rows.u8"][i][47] == 1 for i in rows),
        "Distinct certified owners",
    )
    require([data["keys.u64"][i][0] for i in rows] == offsets, "Owner addresses")
    s, t, u, v = A[3], H[3], A[23], event["receiver_slot"]
    require(s == event["source_seam_slot"] and u == event["source_route_slot"], "Slots")
    for i, j, left, right in ((a, h, s, t), (a, r, u, v)):
        for x, y, p, q in ((i, j, left, right), (j, i, right, left)):
            require(
                data["neighbors.u32"][x][p] == y and data["reverse.u8"][x][p] == q, "Reciprocal gateway"
            )
    ports = [data["ports.u8"][i][p] for i, p in ((a, s), (h, t), (a, u), (r, v))]
    require(A[25:29] == tuple(ports[2:] * 2), "Booked mouths")
    require(
        {A[0], H[0]} == {0, 2} and A[1:3] == H[1:3] == (1, 2) and A[22] == 1 and H[22] == 3,
        "Acquired pair",
    )
    for owner, peer, slot in ((A, H, s), (H, A, t)):
        require(
            owner[4 + slot] == 16 + owner[0] + 4 * peer[0]
            and owner[8 + 2 * slot] + 256 * owner[9 + 2 * slot] == event["formation_rank"],
            "Strict birth",
        )
    require((A[24], A[29], A[34]) == (event["chart"], event["trial"], 10), "Z/Z setting")
    for arm, word in zip(("raw", "corrected"), A[35:37]):
        require(word == event[arm + "_active"] + 2 * event[arm + "_partner"], "Joint signs")
    copies(A[35], A[36], H[45:47], R[37 + v])
    require(R[37 + v] == event["incoming_byte"], "Incoming slot")
    return dict(
        component=event["component_id"],
        rows=rows,
        offsets=offsets,
        slots=[s, t, u, v],
        ports=ports,
        chart=A[24],
        trial=A[29],
        source_load=A[0],
        receiver_load=R[1],
        joint=list(A[35:37]),
        corrected_inferred_birth_change_thirds=inferred_birth_change(A[0], A[36]),
        held=H[46],
        receiver=R[37 + v],
    )


def summarize(events):
    result = {"count": len(events)}
    for i, label in enumerate(("raw", "corrected")):
        counts = Counter(e["joint"][i] for e in events)
        result[label] = dict(words=[counts[w] for w in range(4)], equal=counts[0] + counts[3])
    lower = [e for e in events if decode(e["joint"][1])[0] == 0]
    result["corrected_incoming_lower_by_source_load"] = [
        sum(e["source_load"] == load for e in lower) for load in (0, 2)
    ]
    return result


def classify(events, pairs):
    groups = {"all": events, "idle": [], "antipodal": [], "other": [], "trial_75": []}
    for e in events:
        trial = e["trial"]
        group = "idle" if trial == 0 else "antipodal" if trial in pairs else "other"
        groups[group].append(e)
        if trial == 75:
            groups["trial_75"].append(e)
        if group != "other":
            before, after = decode(e["joint"][1])
            require(before == after, f"Corrected scalar return at {e['component']}")
    return groups


def audit(root):
    run, catalogue, windows, entries = read_windows(root)
    ids = {e[k + "_row"] for e in entries for k in ("source", "partner", "receiver")}
    data, blocks = read_ranges(root, run, ids)
    events = [observe(e, data) for e in entries]
    pairs = pulse_groups()
    groups = classify(events, pairs)
    return dict(
        release=RELEASE,
        run=RUN,
        seed=run["seed"],
        manifest_sha256=RUN_HASH,
        discovery_sha256=DISCOVERY,
        catalogue_sha256=catalogue,
        windows=windows,
        ranges_sha256=RANGES,
        blocks=blocks,
        distinct_owners=len(ids),
        contract_sha256=CONTRACT,
        frame_sha256=FRAME,
        antipodal_trials=sorted(pairs),
        summary={name: summarize(rows) for name, rows in groups.items()},
        fields="source_row,initial_load,chart,trial,raw,corrected",
        observations=[
            ",".join(map(str, [e["rows"][0], e["source_load"], e["chart"], e["trial"], *e["joint"]]))
            for e in events
        ],
        trial_75=groups["trial_75"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--emit", action="store_true", help="Write the receipt to standard output")
    opts = parser.parse_args()
    result = audit(opts.archive)
    body = json.dumps(result, indent=2) + "\n"
    if opts.verify:
        require((HERE / "terminal.json").read_text() == body, "Different terminal receipt")
        print(result["summary"])
    else:
        print(body, end="")
