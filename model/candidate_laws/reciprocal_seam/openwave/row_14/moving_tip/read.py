"""Follow both sharp electric copies beside a Level 202 six-transfer deficit."""

import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from struct import pack
import sys
from types import SimpleNamespace

import numpy as np

from ....electric import CHARGE_THIRDS, repair_terms
from ....particles.observer_census.free_material import census

HERE = Path(__file__).resolve().parent
LDC = HERE.parents[6] / "large-defect-collider/science/electric_catalogue"
INPUT = census.HERE / "readings.json"
RECEIPT = HERE / "receipts.json"
PIN = "7eaa6c5ad696cc7e859b08733de0d48a421afe6a94a589b8560ca8e4074a34fd"


def witness():
    assert census.digest(INPUT) == PIN
    record = json.loads(INPUT.read_bytes())
    assert record["manifest_sha256"] == census.PIN
    return record["witnesses"]["2_to_1"]["longest_with_later_read"]


def distance(history, start, targets):
    found = {start: 0}
    queue = [start]
    for i in queue:
        if set(targets) <= found.keys():
            break
        assert history.core[i] and found[i] < 6
        for _, a, b, _, _ in history.incident(i):
            v = a if i == b else b
            if v not in found:
                found[v] = found[i] + 1
                queue.append(v)
    return [found[i] for i in targets]


def acquire(folder):
    sys.path.insert(0, str(LDC))
    import benches

    sys.path.pop(0)
    manifest = folder / "manifest.json"
    assert census.digest(manifest) == census.PIN
    m = json.loads(manifest.read_bytes())
    for kind in ["coupled", "electric"]:
        key = "native" if kind == "coupled" else kind
        assert m[key + "_kernel_sha256"] == census.digest(
            census.RS / f"coupled/{kind}_run.cpp"
        )
    root = folder / "material"
    h = census.History(root, m["owners"])
    path = witness()["path"]
    ids = [int(np.searchsorted(h.key, np.uint64(u))) for u in path]
    assert [int(h.key[i]) for i in ids] == path
    w = h.trace(ids[0], -1)
    assert w == witness()
    fields = np.memmap(
        root / "electric.i8", mode="r", dtype="i1", shape=(m["owners"], 8)
    )
    table = SimpleNamespace(
        rows=h.row,
        graph=h.peer,
        back=h.back,
        core=h.core,
        keys=h.key,
        ports=h.port,
        fields=fields,
        geometry=json.loads((root / "geometry.json").read_bytes()),
    )
    openings = [int(h.row[i, 0]) for i in ids]
    assert openings == [2, 0, 2, 0, 2, 0, 2]
    shots = []
    copies = []
    for k, (i, j) in enumerate(zip(ids, ids[1:])):
        s = h.peer[i].tolist().index(j)
        tap = benches.walk(table, i, s)["steps"][0]
        assert tap["offset"] == path[k] and tap["peer_offset"] == path[k + 1]
        a, b = path[k : k + 2]
        draw = sha256(
            b"reciprocal-seam-electric\0"
            + pack("<4Q", m["seed"], 0, min(a, b), max(a, b))
        ).digest()[0]
        left_upper = (draw & 1) ^ int(a > b)
        bit = left_upper if k % 2 == 0 else 1 - left_upper
        assert tap["first_primary_flux_thirds"] == (3 * bit if k % 2 == 0 else 0)
        shots.append(bit)
        copies.append(
            [
                tap[a]
                for a in (
                    "rank",
                    "first_primary_flux_thirds",
                    "second_primary_flux_thirds",
                )
            ]
        )
    assert [int(fields[i, 6]) for i in ids] == evolve(shots, 0)[-1]["sham"]
    return dict(
        path=path,
        distances=[distance(h, i, ids[: k + 1]) for k, i in enumerate(ids)],
        original_rank_and_both_changes_thirds=copies,
        paired_shot=shots,
        collider_sha256={
            k: census.digest(LDC / k) for k in ("benches.py", "build.py", "verify.py")
        },
    )


@cache
def service(a, b, bit):
    options = repair_terms(a, b)
    if len(options) == 1:
        x = options[0]
        assert (x.left, x.right, x.flux) == (a, b, 0)
        return a, b, 0, False
    active = [x for x in options if bool(x.flux) == bool(bit)]
    assert len(active) == 2 and 2 * sum(x.amplitude**2 for x in active) == 1
    x = active[0]
    assert (x.left, x.right, x.flux) == (
        active[1].left,
        active[1].right,
        active[1].flux,
    )
    return x.left, x.right, x.flux, True


def evolve(bits, charge):
    sham = [6, 0, 6, 0, 6, 0, 6]
    trial = sham.copy()
    trial[0] = 5 - charge
    result = []
    for j, bit in enumerate(bits):
        active = []
        currents = []
        for arr in (sham, trial):
            x, y, flow, strict = service(*arr[j : j + 2], bit)
            arr[j : j + 2] = [x, y]
            active.append(strict)
            currents.append(flow)
        assert active == [j % 2 == 0, j % 2 == 1]
        assert currents[1] - currents[0] == -3 * bit
        q = [CHARGE_THIRDS[a] for a in sham]
        r = [CHARGE_THIRDS[a] for a in trial]
        diff = [(a - b) // 3 for a, b in zip(r, q, strict=True)]
        before = [charge, *bits[: j + 1]]
        assert diff[: j + 1] == [a - b for a, b in zip(before, before[1:])]
        assert sum(diff) == charge and diff[j + 1] == bit and not any(diff[j + 2 :])
        result.append(dict(sham=q, trial=r, current_thirds=currents, difference=diff))
    return result


def check(data):
    assert data["path"] == witness()["path"]
    bits = data["paired_shot"]
    assert len(bits) == 6 and all(z in (0, 1) for z in bits)
    pairs = [(evolve(w, 0), evolve(w, 1)) for w in product((0, 1), repeat=6)]
    assert (
        len({tuple(t["difference"][j + 1] for j, t in enumerate(x)) for x, _ in pairs})
        == 64
    )
    traces = []
    for c in (0, 1):
        events = [p[c] for p in pairs]
        traces.append(
            Counter(
                tuple((tuple(t["trial"][1:]), tuple(t["current_thirds"])) for t in e)
                for e in events
            )
        )
    assert traces[0] == traces[1] and len(traces[0]) == 64
    comparisons = []
    for j, d in enumerate(data["distances"][1:]):
        assert len(d) == j + 2 and d[-1] == 0 and d[-2] == 1
        shells = []
        for c in (0, 1):
            summed = [
                sum(p[c][j]["difference"][i] for p in pairs) for i in range(j + 2)
            ]
            assert summed == [64 * c - 32] + [0] * j + [32]
            shells.append(
                [
                    sum(v for k, v in zip(d, summed, strict=True) if k == r)
                    for r in range(max(d) + 1)
                ]
            )
        comparisons.append(
            dict(hop=j + 1, distance_to_source=d[0], shell_sums_over_64=shells)
        )
    # A non-source control changes the last sharp branch on a paired replay.
    flipped = bits[:-1] + [1 - bits[-1]]
    shot = [evolve(bits, c)[-1] for c in (0, 1)]
    assert shot[0]["trial"][0] != shot[1]["trial"][0]
    assert evolve(flipped, 0)[-1]["trial"][-1] != shot[0]["trial"][-1]
    assert data["original_rank_and_both_changes_thirds"] == [
        [r["rank"], e["current_thirds"][0], -e["current_thirds"][0]]
        for e, r in zip(evolve(bits, 0), witness()["contacts"][1:-1], strict=True)
    ]
    return dict(
        comparisons=comparisons,
        terminal_shot=shot,
        non_source_traces_per_charge=len(traces[0]),
    )


if __name__ == "__main__":
    assert __debug__
    p = argparse.ArgumentParser()
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if not __debug__ or (args.write and not args.archive):
        raise SystemExit("New acquisition needs --archive and assertions")
    data = (
        acquire(args.archive)
        if args.archive
        else json.loads(RECEIPT.read_bytes())["input"]
    )
    result = dict(
        manifest_sha256=census.PIN,
        source_sha256=PIN,
        design_sha256=census.digest(HERE / "DESIGN.md"),
        input=data,
        output=check(data),
    )
    if args.write:
        with RECEIPT.open("x") as f:
            f.write(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(RECEIPT.read_bytes())
        print(
            "Six transfers, both charge references and all sharp histories reproduced."
        )
