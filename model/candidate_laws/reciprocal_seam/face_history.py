"""Record a separate exact face-clock experiment on a freshly settled Level 202 chart."""

import argparse
from collections import Counter, deque
from fractions import Fraction
from hashlib import file_digest
import json
from pathlib import Path
from struct import pack
from tempfile import TemporaryDirectory

import numpy as np

from .electric import ElectricField


# Fixed instrument on the radius-3000 chart. Offsets use its geometry address base.
HOME = 1597173462
RADIUS = 10
RECEIVERS = ((1597173408, 1597173411), (1597173328, 1597173456))


def digest(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def load_chart(material):
    geo = json.loads((material / "geometry.json").read_text())
    budget = json.loads((material / "electric-summary.json").read_text())
    if geo["level"] != 202 or geo["core_radius"] != 3000:
        raise ValueError("The field instrument requires the declared Level 202 radius-3000 chart")
    count = geo["owners"]
    def mapped(name, dtype, shape):
        return np.memmap(material / name, dtype=dtype, mode="r", shape=shape)
    keys = mapped("keys.u64", "<u8", (count,))
    graph = mapped("neighbors.u32", "<u4", (count, 3))
    reverse = mapped("reverse.u8", "u1", (count, 3))
    core = mapped("core-mask.u8", "u1", (count,))
    rows = mapped("rows.u8", "u1", (count, 48))
    electric = mapped("electric.i8", "i1", (count, 8))
    root = int(np.searchsorted(keys, HOME))
    if root >= count or int(keys[root]) != HOME:
        raise ValueError("Source offset absent")
    region = {root}
    queue = deque([(root, 0)])
    while queue:
        owner, depth = queue.popleft()
        if not core[owner]:
            raise ValueError("Observed chart reaches the simulation halo")
        if depth < RADIUS:
            for n in graph[owner]:
                peer = int(n)
                if peer >= count:
                    raise ValueError("Incomplete gateway in the declared chart")
                if peer not in region:
                    region.add(peer)
                    queue.append((peer, depth + 1))
    initial = {}
    ports = {}
    for i in sorted(region):
        a = int(keys[i])
        ports[a] = []
        for s, n in enumerate(graph[i]):
            j = int(n)
            t = int(reverse[i, s])
            if j >= count or t >= 3 or graph[j, t] != i or reverse[j, t] != s:
                raise ValueError("Inconsistent gateway geometry")
            b = int(keys[j])
            ports[a].append((b, t))
            if j not in region or a >= b:
                continue
            enrolled = (int(rows[i, 7]) >> s) & (int(rows[j, 7]) >> t) & 1
            value, other = int(electric[i, s]), int(electric[j, t])
            if enrolled:
                if value == -128 or value != -other:
                    raise ValueError("Signed primary seam copies disagree")
                initial[(a, b)] = value
            elif (value, other) != (-128, -128):
                raise ValueError("Electric reading attributed to an unenrolled seam")
    faces = []
    visited = set()
    for a, row in ports.items():
        for slot in range(len(row)):
            start = dart = (a, slot)
            cycle = []
            while dart[0] in ports and dart not in visited:
                visited.add(dart)
                owner, entry = dart
                cycle.append(owner)
                next_owner, incoming = ports[owner][entry]
                dart = next_owner, (incoming + 1) % 3
            if cycle and dart == start:
                if len(cycle) not in (5, 6) or len(set(cycle)) != len(cycle):
                    raise ValueError("Invalid native physical face")
                sides = zip(cycle, [*cycle[1:], cycle[0]], strict=True)
                if all(tuple(sorted(side)) in initial for side in sides):
                    faces.append(cycle)
    if not faces or any(receiver not in initial for receiver in RECEIVERS):
        raise ValueError("Declared field chart or receivers unavailable on this preparation")
    provenance = {"level": 202, "source_offset": str(HOME), "chart_radius": RADIUS,
                  "key_offset_base": str(geo["address_base"]), "seed": budget.get("seed"),
                  "shot": budget.get("shot"), "material_summary_sha256": digest(material / "summary.json"),
                  "electric_summary_sha256": digest(material / "electric-summary.json"),
                  "geometry_receipt_sha256": digest(material / "geometry.json")}
    return initial, faces, provenance


def record(initial, faces, receivers, ticks, folder):
    """Advance the native h=1/3 kick exactly with a shared power-of-nine denominator."""
    if ticks < 1:
        raise ValueError("At least one field step is required")
    edges = sorted(initial)
    idx = {edge: i for i, edge in enumerate(edges)}
    cycles = [[(idx[tuple(sorted((a, b)))], 1 if a < b else -1)
               for a, b in zip(face, face[1:] + face[:1], strict=True)] for face in faces]
    observed = [idx[e] for e in receivers]

    def curl(e):
        return [sum(sign * e[i] for i, sign in cycle) for cycle in cycles]

    def boundary(b):
        out = [0] * len(edges)
        for value, cycle in zip(b, cycles, strict=True):
            for i, sign in cycle:
                out[i] += sign * value
        return out

    def divergence(e):
        out = Counter()
        for (a, b), value in zip(edges, e, strict=True):
            out[a] += value
            out[b] -= value
        return out

    starting = [initial[e] for e in edges]
    starting_divergence = divergence(starting)
    native = ElectricField(edges, initial, faces=faces)
    x, y = starting.copy(), [0] * len(faces)
    previous = None
    scale = 1
    with (folder / "ticks.ndjson").open("wb") as stream, (folder / "offsets.u64").open("wb") as index:
        for tick in range(ticks + 1):
            if any(value != scale * starting_divergence[a] for a, value in divergence(x).items()):
                raise ArithmeticError("Circulation changed an enclosed electric budget")
            if tick <= min(ticks, 8):
                if any(native.read(*e) != Fraction(value, scale) for e, value in zip(edges, x, strict=True)):
                    raise ArithmeticError("Scaled-integer and native rational steps disagree")
            index.write(pack("<Q", stream.tell()))
            entry = {"tick": tick, "outward_numerators_hex": [format(x[i], "x") for i in observed],
                     "peer_numerators_hex": [format(-x[i], "x") for i in observed]}
            stream.write(json.dumps(entry, separators=(",", ":")).encode("ascii") + b"\n")
            if tick == ticks:
                break
            c = curl(x)
            y = [9 * v - w for v, w in zip(y, c, strict=True)]
            advance = [9 * v + w for v, w in zip(x, boundary(y), strict=True)]
            if previous is not None:
                independent = [18 * v - 81 * old - forcing for v, old, forcing
                               in zip(x, previous, boundary(c), strict=True)]
                if advance != independent:
                    raise ArithmeticError("Eliminated-face recurrence disagrees")
            previous, x = x, advance
            scale *= 9
            if tick < 8:
                native.step()
        index.write(pack("<Q", stream.tell()))
    # Undo all kicks. Exact division checks keep the inverse from silently rounding.
    for _ in range(ticks):
        unscaled_x = [v - w for v, w in zip(x, boundary(y), strict=True)]
        if any(v % 9 for v in unscaled_x):
            raise ArithmeticError("Nonintegral inverse seam recurrence")
        x = [v // 9 for v in unscaled_x]
        unscaled_y = [v + w for v, w in zip(y, curl(x), strict=True)]
        if any(v % 9 for v in unscaled_y):
            raise ArithmeticError("Nonintegral inverse face recurrence")
        y = [v // 9 for v in unscaled_y]
    if x != starting or any(y):
        raise ArithmeticError("Inverse field run failed to restore the original preparation")
    return {"ticks": ticks, "field_step": "1/3", "unit": "e/3", "denominator": "9^tick",
            "initial_face_field": 0, "receivers_by_offset": [[str(a), str(b)] for a, b in receivers],
            "curl_off_outward_thirds": [initial[e] for e in receivers],
            "chart_edges_and_initial_outward_thirds": [[str(a), str(b), initial[a, b]] for a, b in edges],
            "declared_faces_by_offset": [[str(a) for a in f] for f in faces],
            "audits": {"native_rational_steps": min(8, ticks), "divergence_cuts": ticks + 1,
                       "second_order_steps": ticks - 1, "inverse_steps": ticks},
            "scope": "Parked sharp primary cohort. Every intact enrolled face inside the declared compact chart evolves; exterior face currents are closed off. Field steps are independent of journal versions."}


def run(material, output, ticks):
    initial, faces, origin = load_chart(material)
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        raise FileExistsError(f"Use a fresh destination for the field run: {output}")
    with TemporaryDirectory(dir=output.parent) as staging:
        folder = Path(staging) / "face-field"
        folder.mkdir()
        summary = {**origin, **record(initial, faces, RECEIVERS, ticks, folder)}
        summary["files"] = {p.name: {"sha256": digest(p), "bytes": p.stat().st_size}
                            for p in sorted(folder.iterdir())}
        (folder / "manifest.json").write_text(json.dumps(summary, indent=2) + "\n")
        folder.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ticks", type=int, default=3000)
    args = parser.parse_args()
    run(args.material, args.output, args.ticks)
