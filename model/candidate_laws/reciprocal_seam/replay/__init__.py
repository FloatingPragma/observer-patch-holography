"""Replay and independently audit the Reciprocal Seam observer records."""

import argparse
import ctypes
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from model.executable_model.carrier import federation
from model.experiments.mamenas_visser_formation.geometry import neighbors

from .joined_decode import MAX_ROUND, ROW_BYTES, decode_record

HERE = Path(__file__).resolve().parent
GEOMETRY_FILES = ("neighbors.u32", "reverse.u8", "ports.u8", "colors.u8")
AUDIT_COLUMNS = {
    "distinct_incident_primary_quiet_strict_refused": slice(0, 3),
    "distinct_incident_repeat_quiet_strict_refused": slice(3, 6),
    "terminal_counts_vacant_colour_weak_double": slice(6, 10),
    "endpoint_primary_completions_by_round": slice(10, 14),
}


def topology(level, root):
    """Use the deposited carrier and the release's native slot/colour convention."""
    board = federation(level)
    root_neighbors = np.array([row["neighbors"] for row in root], dtype=np.int32)
    root_back = np.array([row["reciprocal_slots"] for row in root], dtype=np.uint8)
    root_colors = [row["colors"] for row in root]
    adjacent, back = neighbors((root_neighbors, root_back), level, 0, board.cells)
    ends = {}
    for a, b in board.external:
        i, p = divmod(a, 12)
        j, q = divmod(b, 12)
        ends[i, j], ends[j, i] = p, q
    if len(ends) != 3 * board.cells:
        raise ValueError("Expected three distinct gateway neighbours per owner")
    ports = np.empty((board.cells, 3), dtype=np.uint8)
    colors = np.empty_like(ports)
    for owner, peers in enumerate(adjacent):
        parent, shift = owner, 0
        for _ in range(level):
            parent, child = divmod(parent, 4)
            # Corner children rotate by their index. The centre rotates by two.
            shift += min(2, child)
        for slot, other in enumerate(peers):
            ports[owner, slot] = ends[owner, int(other)]
            colors[owner, slot] = root_colors[parent][(slot + shift) % 3]
    return adjacent.astype("<u4"), back, ports, colors


def audit_records(library_path, rows, adjacent, back):
    """Read both ends of every archived event with the release's independent audit."""
    owners = len(adjacent)
    if (owners == 0 or rows.shape != (owners, ROW_BYTES) or rows.dtype != np.uint8
            or adjacent.shape != (owners, 3) or adjacent.dtype != np.dtype("<u4")
            or back.shape != adjacent.shape or back.dtype != np.uint8
            or not all(a.flags.c_contiguous for a in (rows, adjacent, back))):
        raise ValueError("Wrong typed row or gateway arrays for the native readback")
    library = ctypes.CDLL(str(library_path))
    check = library.audit
    count = ctypes.c_uint64
    pointer = ctypes.c_void_p
    check.argtypes = [pointer] * 5 + [count, count, pointer]
    check.restype = None
    totals = (count * 32)()
    check(rows.ctypes.data, adjacent.ctypes.data, back.ctypes.data, None, None,
          owners, owners, ctypes.addressof(totals))
    if totals[26] or totals[27] or totals[29] != owners:
        raise ValueError(
            f"Readback found {totals[26]} disagreements across {totals[27]} rows "
            f"with {totals[29]} of {owners} rows checked"
        )
    pairs = {}
    for batch, offset in (("primary", 14), ("repeat", 20)):
        pairs[batch] = {
            "traced_pairs": totals[offset],
            "opposite_bits_X_Y_Z": totals[offset + 1:offset + 4],
            "ends_away_from_formation_owner": totals[offset + 4:offset + 6],
        }
    return {
        **{key: totals[index] for key, index in AUDIT_COLUMNS.items()},
        "rows_verified": totals[29],
        "mismatching_rows": totals[27],
        "mismatching_comparisons": totals[26],
        "native_pairs": pairs,
    }


def generate(level, seed, fixture):
    """Execute the bound kernel and geometry, before applying any outcome test."""
    if sys.byteorder != "little":
        raise ValueError("The released kernel requires little-endian geometry and row offsets")
    arrays = topology(level, fixture["native_root"])
    owners = len(arrays[0])
    if set(fixture["source_sha256"]) != {"joined_run.cpp", "verify_rows.cpp", "joined_decode.py"}:
        raise ValueError("The kernel, decoder and cross-end verifier require source bindings")
    for name, expected in fixture["source_sha256"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Release source differs from its recorded hash: {name}")
    if level == fixture["level"]:
        for name, array in zip(GEOMETRY_FILES, arrays):
            if sha256(array.tobytes()).hexdigest() != fixture["input_sha256"][name]:
                raise ValueError(f"Native pilot geometry differs from the release: {name}")

    with TemporaryDirectory(prefix="reciprocal-seam-") as folder:
        work = Path(folder)
        for name, array in zip(GEOMETRY_FILES, arrays):
            array.tofile(work / name)
        kernel = work / "joined_run"
        # The finite pilot needs no OpenMP runtime. The serial build uses the same
        # kernel and the release receipt checks its complete output.
        subprocess.run(["c++", "-O2", "-std=c++17", HERE / "joined_run.cpp", "-o", kernel],
                       check=True)
        rows_path, summary_path = work / "rows.u8", work / "summary.json"
        subprocess.run([
            kernel, "--owners", str(owners), "--seed", str(seed), "--keys", "implicit",
            "--neighbors", work / GEOMETRY_FILES[0], "--reverse", work / GEOMETRY_FILES[1],
            "--ports", work / GEOMETRY_FILES[2], "--colors", work / GEOMETRY_FILES[3],
            "--rows", rows_path, "--summary", summary_path,
        ], check=True)
        row_bytes = rows_path.read_bytes()
        rows = np.frombuffer(row_bytes, dtype=np.uint8).reshape(owners, ROW_BYTES)
        summary = json.loads(summary_path.read_text())
    return rows, arrays, summary


def replay(level, seed, fixture):
    """Compile the released kernel and verify the complete deposited observer history."""
    rows, arrays, summary = generate(level, seed, fixture)
    with TemporaryDirectory(prefix="reciprocal-seam-verify-") as folder:
        verifier = Path(folder) / "verify_rows.so"
        subprocess.run(["c++", "-O2", "-std=c++17", "-shared", "-fPIC", HERE / "verify_rows.cpp",
                        "-o", verifier], check=True)
        audit = audit_records(verifier, rows, arrays[0], arrays[1])

    rows_hash = sha256(rows.tobytes()).hexdigest()
    recorded_pilot = (level, seed) == (fixture["level"], fixture["seed"])
    if recorded_pilot:
        expected_audit = {key: fixture["audit"][key] for key in audit}
        if (rows_hash != fixture["observed_rows_sha256"]
                or summary != fixture["summary"] or audit != expected_audit):
            raise ValueError("Replayed observer records differ from the deposited pilot")
    result = {
        "candidate": "Reciprocal Seam",
        "released_name": "joined law",
        "level": level,
        "recorded_pilot_reproduced": recorded_pilot,
        "observed_rows_sha256": rows_hash,
        "summary": summary,
        "audit": audit,
    }
    return result, rows, arrays


def observer_record(owner, cut, rows, arrays):
    adjacent, back, ports, _ = arrays
    peers = []
    for slot, other in enumerate(adjacent[owner]):
        peers.append({
            "owner": str(other),
            "local_port": int(ports[owner, slot]),
            "peer_port": int(ports[other, back[owner, slot]]),
        })
    return decode_record(rows[owner].tobytes(), owner=str(owner), peers=peers, round_cut=cut)


def main(argv=None):
    fixture = json.loads((HERE / "pilot.json").read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=(0, 1, 2), default=fixture["level"])
    parser.add_argument("--seed", type=int, default=fixture["seed"])
    parser.add_argument("--observer", type=int, help="show one observer's native address and records")
    parser.add_argument("--round", type=int, choices=range(MAX_ROUND + 1), default=MAX_ROUND,
                        help="latest cut shown in the selected observer record")
    args = parser.parse_args(argv)
    if not 0 <= args.seed < 2**64:
        parser.error("--seed must fit in an unsigned 64-bit integer")
    if args.observer is not None and not 0 <= args.observer < 20 * 4**args.level:
        parser.error("--observer is outside the selected sphere")
    try:
        result, rows, arrays = replay(args.level, args.seed, fixture)
    except FileNotFoundError as exc:
        if exc.filename == "c++":
            parser.exit(1, "Reciprocal Seam replay requires a C++17 compiler named c++.\n")
        raise
    if args.observer is not None:
        result["observer"] = observer_record(args.observer, args.round, rows, arrays)
    print(json.dumps(result, indent=2))
    return 0
