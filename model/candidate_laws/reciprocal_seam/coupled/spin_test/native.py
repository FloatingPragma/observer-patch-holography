"""Replay native formation, acquisition and two changed weak sources on the complete pilot."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

import numpy as np

from ...experiments.neutral_current.native_preparation import build_table
from ....reciprocal_seam_history.source import stage_sources, verified_blob
from ..geometry import GEOMETRY_FILES, pilot_geometry, topology
from ..coupled_decode import STATUS
from ..native import HERE, PILOT_SEED


SOURCE_ARCHIVE_SHA256 = "7d5f89266e16466d131b652d455f7eb85523452d45806fa304ff69e78903f93d"
NUMERIC_OFFSET = 8 + 20736 + 3600 + 60 + 120 + 1440  # five layout/rotation tables
PROBABILITIES = 120 * 157 * 24 * 2
SPIN_SHAPE = (120, 157, 3, 3, 2)


def formations(prefix, adjacent, back):
    """Rebook the sealed gateway batch without access to any terminal field."""
    n = len(prefix)
    if prefix.shape != (n, 22) or prefix.dtype != np.uint8 or adjacent.shape != (n, 3) or back.shape != (n, 3):
        raise ValueError("Expected a complete native cut-one chart")
    loads = list(map(int, prefix[:, 0]))
    offers = prefix[:, 7]
    ballots = [int.from_bytes(bytes(p[14:22]), "little") for p in prefix]
    if max(loads) > 2 or max(offers) > 7 or len(set(ballots)) != n:
        raise ValueError("Malformed native preparation or ballot")
    edges = []
    for a in range(n):
        if len(set(map(int, adjacent[a]))) != 3:
            raise ValueError("Distinct peer owners required")
        for s in range(3):
            b, t = int(adjacent[a, s]), int(back[a, s])
            if not (0 <= b < n and b != a and 0 <= t < 3 and adjacent[b, t] == a and back[b, t] == s):
                raise ValueError("Incomplete or nonreciprocal native chart")
            if a < b:
                hi, lo = sorted((ballots[a], ballots[b]), reverse=True)
                edges.append((hi, lo, a, s, b, t))
    pairs = []
    slots = [255] * n
    for _, _, a, s, b, t in sorted(edges, reverse=True):
        x, y = loads[a], loads[b]
        admitted = offers[a] & (1 << s) and offers[b] & (1 << t)
        status = int(abs(x - y) == 2) if admitted else 3
        if (prefix[a, 4 + s] != x + 4*y + 16*status or
                prefix[b, 4 + t] != y + 4*x + 16*status):
            raise ValueError("Native guard and reciprocal service records disagree")
        if status == 1:
            loads[a] = loads[b] = 1
            slots[a], slots[b] = s, t
            pairs.append((a, b))
    for i, slot in enumerate(slots):
        payload = 2 if slot < 3 else int(loads[i] == 1)
        if tuple(prefix[i, 1:4]) != (loads[i], payload, slot):
            raise ValueError("Inconsistent settled stock or original partner")
    return tuple(sorted(pairs))


def compare_records(rows, pairs, adjacent, back):
    """Compare every weak-spin record on the complete, implicitly addressed pilot."""
    if rows.shape != (len(adjacent), 48) or rows.dtype != np.uint8:
        raise ValueError("Expected complete native terminal rows")
    if len({end for pair in pairs for end in pair}) != 2 * len(pairs):
        raise ValueError("Duplicate original stock in formation roster")
    gates = Counter()
    events = []
    active_sources = np.zeros(len(rows), dtype=bool)
    weak_arrivals = np.zeros((len(rows), 3), dtype=bool)
    for a, b in pairs:
        r, held = rows[a], rows[b]
        status = int(r[22])
        partner_slot = int(r[3])
        if (partner_slot >= 3 or adjacent[a, partner_slot] != b or
                held[3] != back[a, partner_slot] or r[2] != 2 or held[2] != 2):
            raise ValueError("A reading was attributed to the wrong original partner")
        if status not in (1, 4, 5, 7, 8) or held[22] != 3 or r[47] != 1 or held[47] != 1:
            raise ValueError("Invalid terminal status for an original pilot pair")
        gates[STATUS[status]] += 1
        slot = int(r[23])
        if slot >= 3:
            raise ValueError("Invalid sibling route")
        receiver, arrival = int(adjacent[a, slot]), int(back[a, slot])
        sibling = 4 * (a // 4) + (0 if a % 4 == 3 else 3)
        if receiver != sibling:
            raise ValueError("The spin route does not lead to the booked native sibling")
        if status != 1:
            if (np.any(r[34:37] != 255) or np.any(held[45:47] != 255) or
                    rows[receiver, 37 + arrival] != 255):
                raise ValueError("Rejected formation has a spin reading")
            continue
        own, other = int(r[34]) % 4, int(r[34]) // 4
        raw, corrected = map(int, r[35:37])
        if (own > 2 or other > 2 or held[45] != other or max(raw, corrected) >= 4
                or int(r[24]) >= 120 or int(r[29]) >= 157
                or held[46] != (raw >> 1) + 2*(corrected >> 1)
                or rows[receiver, 37 + arrival] != 16 + 2*(raw & 1) + (corrected & 1)):
            raise ValueError("Original partner or receiver disagrees with acquired spin record")
        events.append({"owners": [a, b, receiver], "chart": int(r[24]), "trial": int(r[29]),
                       "axes": [own, other], "raw": raw, "corrected": corrected})
        active_sources[a] = True
        weak_arrivals[receiver, arrival] = True
    if np.any((rows[:, 34:37] != 255) != active_sources[:, None]):
        raise ValueError("An unattributed active spin reading was published")
    other_arrivals = rows[:, 37:40][~weak_arrivals]
    if np.any((other_arrivals != 255) & ((other_arrivals < 8) | (other_arrivals > 11))):
        raise ValueError("An unattributed receiver spin reading was published")
    held_owners = {event["owners"][1] for event in events}
    for column in (45, 46):
        if set(np.flatnonzero(rows[:, column] != 255)) != held_owners:
            raise ValueError("An unattributed held-partner reading was published")
    return {"formed": len(pairs), "acquisition": dict(sorted(gates.items())), "events": events}


def changed_table(original, mode):
    """Replace only the initial weak-pair state in the compiled product correlations."""
    offset = NUMERIC_OFFSET + PROBABILITIES * 8
    if original[:8] != b"RSCPv2\0\0" or len(original) != offset + np.prod(SPIN_SHAPE)*8:
        raise ValueError("Unexpected coupled table layout")
    spin = np.frombuffer(original, dtype="<f8", offset=offset).reshape(SPIN_SHAPE).copy()
    if not np.all(np.isfinite(spin)) or np.max(np.abs(spin)) > 1 + 1e-10:
        raise ValueError("Invalid source correlations")
    if mode == "independent":
        spin.fill(0)
    elif mode == "z_dephased":
        # Local dephasing on the held qubit kills X,Y and leaves Z invariant.
        spin[:, :, :, :2, :] = 0
    else:
        raise ValueError("Unknown changed weak source")
    return original[:offset] + spin.tobytes()


def check_same_apparatus(original, alternative, report, active_offset=0):
    """Keep every active draw fixed and allow only the registered axis intervention."""
    if active_offset not in (0, 1, 2) or original.shape != alternative.shape:
        raise ValueError("Invalid active offset or record shape")
    allowed = np.zeros_like(original)
    for event in report["events"]:
        a, b, _ = event["owners"]
        own, held = event["axes"]
        if alternative[a, 34] != (own + active_offset) % 3 + 4*held:
            raise ValueError("Logged weak axes disagree with the active intervention")
        allowed[a, 34] = 3
        allowed[a, 35:37] = 2
        allowed[b, 46] = 3
    if np.any((original ^ alternative) & ~allowed):
        raise ValueError("A changed weak source altered the common apparatus or active draw")


def deposited_table(bundle, regenerated):
    """Audit the regenerated tables against the actual tables.bin run by the release."""
    data = bundle.read_bytes()
    if sha256(data).hexdigest() != SOURCE_ARCHIVE_SHA256:
        raise ValueError("Unexpected deposited coupled-v2 source archive")
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        table = archive.extractfile("producer/tables.bin").read()
        for name in ("coupled_run.cpp", "boundary_closure.hpp"):
            released = archive.extractfile("producer/" + name).read()
            if released.replace(b"\r\n", b"\n") != verified_blob(name).replace(b"\r\n", b"\n"):
                raise ValueError("Native producer differs from the deposited source")
    expected = json.loads((HERE.parent / "level13_audit.json").read_text())["acquisition_tables_sha256"]
    if sha256(table).hexdigest() != expected or table[:NUMERIC_OFFSET] != regenerated[:NUMERIC_OFFSET]:
        raise ValueError("Deposited table hash or discrete native chart mismatch")
    if len(table) != len(regenerated):
        raise ValueError("Deposited table length mismatch")
    actual, compiled = (np.frombuffer(blob, "<f8", offset=NUMERIC_OFFSET) for blob in (table, regenerated))
    errors = np.abs(actual - compiled)
    if not np.all(errors <= 1e-10):
        raise ValueError("Rebuilt response differs beyond the compiler covariance tolerance")
    return table, {"regenerated_sha256": sha256(regenerated).hexdigest(),
                   "deposited_sha256": expected,
                   "maximum_choi_probability_difference": float(errors[:PROBABILITIES].max()),
                   "maximum_weak_correlation_difference": float(errors[PROBABILITIES:].max())}


def compile_sampler(path, offset):
    """Compile the released kernel or insert one temporary active-axis intervention."""
    if offset not in (0, 1, 2):
        raise ValueError("Unknown active setting intervention")
    original_dir = stage_sources(path)
    source = original_dir / "coupled_run.cpp"
    if offset:
        released = source.read_bytes().replace(b"\r\n", b"\n")
        digest = "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1"
        marker = b"            r[34]=own+4*held;"
        if sha256(released).hexdigest() != digest or released.count(marker) != 1:
            raise ValueError("The intervention requires the deposited coupled sampler")
        # Change the active choice after both nominal assignments, before the
        # axis receipt and the actual correlation lookup. The held choice is untouched.
        source = path / f"active_offset_{offset}.cpp"
        line = f"            own=(own+{offset})%3;\n".encode("ascii")
        source.write_bytes(released.replace(marker, line + marker))
    executable = path / f"run{offset}"
    subprocess.run(["c++", "-std=c++17", "-O2", "-I", original_dir, source, "-o", executable], check=True)
    return executable


def intervention_counts(outputs):
    """Compare actual held bits against a predictor unaware of the active offset."""
    base = outputs["original"]["events"]
    result = {}
    for arm in ("raw", "corrected"):
        nominal = [event[arm] >> 1 for event in base]
        alternatives = [[event[arm] >> 1 for event in outputs[f"offset_{i}"]["events"]] for i in (1, 2)]
        changed = [[a != b for a, b in zip(nominal, bits, strict=True)] for bits in alternatives]
        # For three balanced offsets, every nonconstant binary triple costs
        # even the best single preassigned held answer one miss out of three.
        result[arm] = {"baseline_predictor_misses": [sum(column) for column in changed],
                       "best_fixed_held_bit_misses_over_three_offsets":
                           sum(one or two for one, two in zip(*changed, strict=True)),
                       "three_offset_readings": 3 * len(base)}
    return result


def replay(bundle=None, *, intervene=False):
    if sys.byteorder != "little":
        raise ValueError("The coupled-v2 kernel uses little-endian numeric tables")
    fixture = pilot_geometry()
    arrays = topology(2, fixture["native_root"])
    adjacent, back, _, _ = arrays
    n = len(adjacent)
    expected = json.loads((HERE / "pilot-audit.json").read_text())["full_row_digest"]
    with TemporaryDirectory(prefix="v2-spin-") as work:
        path = Path(work)
        for name, array in zip(GEOMETRY_FILES, arrays, strict=True):
            array.tofile(path / name)
        table = build_table(path)
        executable = compile_sampler(path, 0)
        original_table = table.read_bytes()
        outputs = {}
        if bundle is not None:
            original_table, outputs["table_comparison"] = deposited_table(bundle, original_table)
            table.write_bytes(original_table)
        alternatives = ("offset_1", "offset_2") if intervene else ("independent", "z_dephased")
        for mode in ("original", *alternatives):
            offset = 0
            if intervene and mode != "original":
                offset = 1 if mode == "offset_1" else 2
                executable = compile_sampler(path, offset)
            elif mode != "original":
                table.write_bytes(changed_table(original_table, mode))
            output = path / (mode + ".u8")
            subprocess.run([executable, "--geometry", path, "--owners", str(n), "--seed", str(PILOT_SEED),
                            "--core", "all", "--keys", "implicit", "--tables", table,
                            "--rows", output, "--summary", path / (mode + ".json")], check=True)
            raw = output.read_bytes()
            rows = np.frombuffer(raw, np.uint8).reshape(n, 48)
            if mode == "original":
                if sha256(raw).hexdigest() != expected:
                    raise ValueError("Native baseline differs from deposited 320-owner pilot")
                baseline = rows
                pairs = formations(rows[:, :22], adjacent, back)
            else:
                check_same_apparatus(baseline, rows, outputs["original"], offset)
            outputs[mode] = compare_records(rows, pairs, adjacent, back)
            outputs[mode]["row_sha256"] = sha256(raw).hexdigest()
            outputs[mode]["table_sha256"] = sha256(table.read_bytes()).hexdigest()
        if intervene:
            outputs["fixed_seed_active_intervention"] = intervention_counts(outputs)
    return outputs


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--deposited-source", type=Path, help="published coupled-v2 source.tar.gz")
    parser.add_argument("--intervene-active", action="store_true", help="repeat with fixed active-axis offsets 0,1,2")
    args = parser.parse_args()
    print(json.dumps(replay(args.deposited_source, intervene=args.intervene_active), indent=2))
