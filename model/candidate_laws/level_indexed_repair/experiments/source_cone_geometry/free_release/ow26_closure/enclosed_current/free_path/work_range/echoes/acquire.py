"""Release five ordinary probes and try a receiver-triggered paid return."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
A, F = OLD["A"], OLD["F"]
PRICERS = (0, 1, 2, 4, 6)
TAG = 1


def words(bank, cut):
    new = bank.credit + bank.debit
    return {
        str(u): bank.words(u)[cut[u] :].tobytes().hex()
        for u in map(int, np.flatnonzero(new != cut))
    }


def trial(base, source, target=None, q=0, tag=False, reverse=False):
    grants = {source: 1}
    if q:
        grants[target] = q
    bank = A["reserve"](base, grants)
    cut = base.credit + base.debit
    A["advance_reserved"](bank, {source: 1}, limit=0)
    if target is not None:
        while not bank.settled and bank.credit[target] == base.credit[target]:
            bank.advance(limit=1, reverse=reverse)
        if bank.credit[target] == base.credit[target]:
            return None
        stamp = int(bank.credit[target] + bank.debit[target])
        earlier = words(bank, cut)
        assert not np.any(bank.mask)
        if tag:
            bank.mask[target] |= TAG
        if q:
            A["advance_reserved"](bank, {target: q}, limit=0)
            assert bank.funding_log[target, stamp][-1] == q
        trigger = dict(at=stamp, paid=q, prefix=earlier)
    else:
        trigger = None
    bank.advance(reverse=reverse)
    assert bank.settled
    return dict(
        opening=[int(base.credit[u]) for u in PRICERS],
        release=[source, int(cut[source])],
        books=words(bank, cut),
        trigger=trigger,
    )


def locations(start, row, mesh):
    logs = {
        int(u): [v % 8 for v in bytes.fromhex(z) if v % 8 < 3]
        for u, z in row["books"].items()
    }
    pos = {u: 0 for u in logs}
    path = [start]
    while path[-1] != mesh.sink and pos.get(path[-1], 0) < len(logs.get(path[-1], [])):
        u = path[-1]
        port = logs[u][pos[u]]
        pos[u] += 1
        path.append(int(mesh.near[u, port]))
    return path


def run():
    mesh = A["prepare"](202, seed=1477)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](
        replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    active, pulse = F["shot"](blank, 0, 96)
    assert (
        pulse
        == F["load"](HERE.parents[2] / "books.json.gz")["202/1477"]["books"][
            "central/96"
        ]
    )
    banks = {"blank": blank, "treated": active}
    result = dict(routes={}, controls={}, sink=int(mesh.sink))
    reached = []
    returned = []
    for arm, base in banks.items():
        for a in PRICERS:
            row = trial(base, a)
            assert row == trial(base, a, reverse=True)
            path = locations(a, row, mesh)
            result["routes"][f"{arm}/{a}"] = row
            for b in PRICERS:
                if b == a or b not in path:
                    continue
                hit = (arm, a, b)
                reached.append(hit)
                if a in path[path.index(b) + 1 :]:
                    returned.append(hit)
    attempts = sorted(returned) + sorted(set(reached) - set(returned))
    for arm, a, b in attempts:
        base = banks[arm]
        cases = {}
        for q in (0, 2):
            for tag in (False, True):
                row = trial(base, a, b, q, tag)
                assert row and row == trial(base, a, b, q, tag, reverse=True)
                cases[f"{q}/{int(tag)}"] = row
        result["controls"][f"{arm}/{a}/{b}"] = cases
        if any(
            any(
                v // 8 & TAG and v % 8 >= 3
                for v in bytes.fromhex(cases[f"{q}/1"]["books"].get(str(a), ""))
            )
            for q in (0, 2)
        ):
            break
    used = {u for row in result["routes"].values() for u in row["books"]}
    for cases in result["controls"].values():
        for row in cases.values():
            used.update(row["books"])
    result["roster"] = {
        u: [mesh.near[int(u)].tolist(), mesh.priority[int(u)].tolist()]
        for u in sorted(used)
    }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Native free launches and reply controls reproduce.")
