"""Receive existing native credit reports on two physically unchanged paths."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
INFO = HERE.parents[2] / "joint/pair_line/return_scan/natural/information/books.json.gz"
sys.path.insert(0, str(HERE.parents[4]))
from engine import Settlement, prepare  # noqa: E402


def name(mesh, u):
    return 2 * int(mesh.names[u // 2]) + u % 2


def distances(mesh, source):
    depth = {source: 0}
    todo = deque([source])
    while todo:
        u = todo.popleft()
        for raw in mesh.near[u]:
            v = int(raw)
            if v != mesh.sink and v not in depth:
                depth[v] = depth[u] + 1
                todo.append(v)
    return depth


def listen_at(original, source, target):
    # A whole-home swap preserves both register parities and hence native
    # issuing visits. Keep each receiver's priority order in physical names.
    n = original.sink
    homes = np.arange(n // 2, dtype=np.int32)
    home = source // 2
    homes[0], homes[home] = homes[home], homes[0]
    order = np.append(
        (2 * homes[:, None] + np.array([0, 1], dtype=np.int32)).ravel(), np.int32(n)
    )
    ids = np.argsort(order).astype(np.int32)
    pri = original.priority[order]
    mesh = replace(
        original,
        names=[original.names[int(i)] for i in homes],
        near=ids[original.near[order]],
        priority=np.where(pri < 0, -1, ids[pri]).astype(np.int32),
        bea=int(ids[target]),
        sources=[int(ids[u]) for u in original.sources],
        stock=original.stock[order].copy(),
        hand=original.hand[order].copy(),
        mask=original.mask[order].copy(),
        active=original.active[order].copy(),
    )
    assert ids[source] == 0 and mesh.bea % 2 == 1 and original.active[target]
    assert all(name(mesh, int(ids[u])) == name(original, u) for u in range(n))
    assert np.array_equal(order[mesh.near[ids]], original.near)
    restored = np.where(mesh.priority[ids] < 0, -1, order[mesh.priority[ids]])
    assert np.array_equal(restored, original.priority)
    return mesh, ids


def capture(mesh, ids, original, baseline, remove):
    watched = (0, mesh.bea)
    bank = Settlement(mesh)
    dates = [[], []]
    while not bank.settled:
        bank.advance(limit=1)
        half = int(bank.progress[0])
        for u, stamps in zip(watched, dates, strict=True):
            n = int(bank.credit[u] + bank.debit[u]) - len(stamps)
            stamps.extend([half] * n)

    assert np.array_equal(bank.credit[ids], baseline.credit)
    assert np.array_equal(bank.debit[ids], baseline.debit)
    assert np.array_equal(bank.stock[ids], baseline.stock)
    assert np.array_equal(bank.hand[ids], baseline.hand)
    for old in np.flatnonzero(original.active):
        received = bank.words(int(ids[old]))
        expected = baseline.words(old)
        if remove:
            expected = expected & (255 - (remove << 3))
        assert np.array_equal(received, expected)
    assert np.array_equal(bank.mask[ids], baseline.mask & (255 - remove))
    endpoints = {}
    for side, (u, stamps) in enumerate(zip(watched, dates, strict=True)):
        endpoints["ST"[side]] = dict(
            name=name(mesh, u),
            ports=[
                None if v == mesh.sink else name(mesh, int(v)) for v in mesh.near[u]
            ],
            slots=[None if v < 0 else name(mesh, int(v)) for v in mesh.priority[u]],
            words=bank.words(u).tobytes().hex(),
            service=stamps,
            peer=bank.front[side, : int(bank.credit[u])].tolist(),
        )
    return dict(endpoints=endpoints, clearance=int(bank.progress[0]))


def take():
    original = prepare(202, placement=1, seed=1477, stock=4)
    baseline = Settlement(original).advance()
    assert baseline.settled
    info = json.loads(gzip.decompress(INFO.read_bytes()))["202"]
    far_report = info["examples"]["local/new/8"][1]
    near_source, far_source = original.sources[:2]
    far = int(far_report["name"])
    names = {name(original, u): u for u in range(original.sink)}
    near_depth = distances(original, near_source)
    near = min(name(original, u) for u, n in near_depth.items() if n == 5)
    data = dict(issues=int(baseline.debit.sum()), homes=len(original.names), rows={})
    for path, source, bit, target, distance in (
        ("near", near_source, 1, near, 5),
        ("far", far_source, 2, far, 95),
    ):
        t = names[target]
        assert distances(original, source)[t] == distance
        mesh, ids = listen_at(original, source, t)
        shots = {}
        for arm, remove in (("marked", 0), ("erased", bit)):
            masks = mesh.mask.copy()
            assert masks[0] == bit
            masks[0] &= 255 - remove
            shots[arm] = capture(
                replace(mesh, mask=masks), ids, original, baseline, remove
            )
        for ep in ("S", "T"):
            marked = shots["marked"]["endpoints"][ep]
            erased = shots["erased"]["endpoints"][ep]
            for key in ("name", "ports", "slots", "service", "peer"):
                assert marked[key] == erased[key]
        if path == "far":
            assert shots["marked"]["endpoints"]["T"]["words"].startswith(
                far_report["raw"]
            )
        data["rows"][path] = dict(bit=bit, depth=distance, shots=shots)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(take(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All four native report runs matched the original physical notebooks to clearance."
    )
