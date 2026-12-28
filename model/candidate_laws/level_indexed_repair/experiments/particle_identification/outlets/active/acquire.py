"""Probe the next two doors of covered outlets on independent copies of each cleared cut."""

import argparse
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "full"))
import run as full
from continuation import reserve, advance_reserved

DATA = HERE.parents[3] / "openwave/collection"
SITES = tuple(range(32, 38))


def witness_set(mesh, h):
    # The exterior observers know who can pay them. No outlet order here.
    return [u for u in range(mesh.sink) if h in mesh.priority[u]]


def probe(mesh, hidden, volume, parent):
    watches = {h: witness_set(mesh, h) for h in hidden}
    witnesses = set().union(*watches.values())
    assert len(witnesses) == 2 * len(hidden)
    markers = {
        int(x)
        for u in witnesses
        for x in mesh.priority[u]
        if x >= 0 and x not in hidden
    }
    assert all(any(x in markers for x in mesh.priority[u]) for u in witnesses)
    grants = {u: 3 for u in markers}
    grants.update({h: volume for h in hidden})
    assert parent.settled and np.all(parent.stock[mesh.active] == 1)
    start = parent.credit + parent.debit
    bank = reserve(parent, grants)
    initial = int(bank.progress[0]) % 2
    advance_reserved(bank, grants, limit=2 + ((hidden[0] - initial) % 2))

    def words(u):
        return [int(w) % 8 for w in bank.words(u)[int(start[u]) :]]

    def name(u):
        return int(2 * mesh.names[u // 2] + u % 2)

    if mesh.level == 202:
        for u in np.flatnonzero(bank.credit + bank.debit != start):
            for k in words(u):
                if k < 3:
                    v = full.chart(name(u))[k]
                    target = mesh.near[u, k]
                    assert (
                        full.drain(v // 2) if target == mesh.sink else name(target) == v
                    )

    output = {}
    for h, pair in watches.items():
        issued = words(h)[:volume]
        assert len(issued) == volume and all(w < 3 for w in issued)
        readings = {}
        for v in pair:
            book = words(v)
            end = next(i for i, w in enumerate(book) if w < 3)
            incoming = [int(mesh.priority[v, w - 3]) for w in book[:end]]
            assert end > 0 and set(incoming) - {h} == set(mesh.priority[v]) & markers
            assert incoming.count(h) == sum(mesh.near[h, k] == v for k in issued)
            readings[name(v)] = [name(u) for u in incoming]
        output[name(h)] = readings
    return output


def scans(mesh, sites, parent):
    table = {}
    for lane in (0, 1):
        group = [h for h in sites if h % 2 == lane]
        if group:
            for n in (1, 2):
                for h, seen in probe(mesh, group, n, parent).items():
                    table.setdefault(h, []).append(seen)
    return table


def archives(phase):
    path = DATA / f"phase-{phase}-books.npz"
    with np.load(path, allow_pickle=False) as z:
        mesh = full.prepare(0, seed=int(z["seed"]))
        menu = [m for n in z["menu"].tolist() for m in (n, 63 ^ n)] + [
            1 << i for i in range(6)
        ]
        assert np.array_equal(mesh.near, z["near"])
        assert np.array_equal(mesh.priority, z["priority"])
        start, tape, cuts = z["start"], z["tape"], z["cuts"]
    # The simulator prepares the original grants. No hidden ready side
    # is restored. Commissioning uses only uncovered sites 0 through 31.
    reset = {}
    for u in range(32):
        events = tape[start[u] + cuts[56, u] : start[u] + cuts[57, u]]
        reset[u] = int(2 * np.count_nonzero(events % 8 < 3) - len(events))
    bank = full.Settlement(mesh).advance()
    reports = [scans(mesh, SITES, bank)]
    for mask in menu + [None] + menu:
        grants = reset if mask is None else [u for u in SITES if mask >> (u - 32) & 1]
        bank = reserve(bank, grants)
        advance_reserved(bank, grants)
        assert np.array_equal(bank.credit + bank.debit, cuts[len(reports)])
        reports.append(scans(mesh, SITES, bank))
    for u in range(38):
        assert np.array_equal(bank.words(u), tape[start[u] : start[u + 1]])
    return dict(digest=sha256(path.read_bytes()).hexdigest(), cuts=reports)


def count(mesh, h, before, after):
    result = {}
    for v in witness_set(mesh, h):
        i = mesh.near[v].tolist().index(h)
        j = mesh.priority[v].tolist().index(h)
        seq = after.words(v)[int(before.credit[v] + before.debit[v]) :] % 8
        u = 2 * mesh.names[v // 2] + v % 2
        result[u] = [
            int(np.count_nonzero(seq == i)),
            int(np.count_nonzero(seq == 3 + j)),
        ]
    return result


def rival():
    source = DATA / "unknown-grant.json"
    ref = json.loads(source.read_bytes())
    mesh = full.prepare(0, seed=1477)
    init = full.Settlement(mesh).advance()
    parent = reserve(init, [32])
    advance_reserved(parent, [32])
    h = ref["hidden"]
    result = []
    before = scans(mesh, [h], parent)
    for extra in (0, 1):
        grants = ref["visibleGrants"] + [h] * extra
        bank = reserve(parent, grants)
        advance_reserved(bank, grants)
        visible = [
            [
                u,
                len(bank.words(u)),
                int(bank.credit[u]),
                sha256(bank.words(u).tobytes()).hexdigest(),
            ]
            for u in range(38)
            if u != h
        ]
        assert visible == ref["identicalWorkingBooks"]
        result.append(
            dict(
                opening=before,
                closing=scans(mesh, [h], bank),
                original=count(mesh, h, parent, bank),
                creditAtCut={u: int(bank.credit[u]) for u in witness_set(mesh, h)},
            )
        )
    return dict(digest=sha256(source.read_bytes()).hexdigest(), runs=result)


def high(radius):
    path = HERE.parent / "full/books.json.gz"
    d = json.loads(gzip.decompress(path.read_bytes()))
    covered = {
        int(u) for cases in d["arms"].values() for b in cases for u in b["words"]
    }
    covered.add(full.PAYER)
    for _ in range(radius):
        covered |= {v for u in covered for v in full.chart(u)}
    mesh, h = full.native_map(covered)
    cold = full.Settlement(mesh).advance()
    results = {}
    for mode, groups in d["schedules"].items():
        bank = cold
        sequence = []
        previous = scans(mesh, [h], bank)
        for dose, original in zip(groups, d["arms"][mode], strict=True):
            grants = {h: dose} if dose else {}
            later = reserve(bank, grants)
            advance_reserved(later, grants)
            assert later.settled
            words = {}
            for u in np.flatnonzero(
                later.credit + later.debit != bank.credit + bank.debit
            ):
                name = 2 * mesh.names[u // 2] + int(u % 2)
                local = later.words(u)[int(bank.credit[u] + bank.debit[u]) :]
                words[str(name)] = local.tobytes().hex()
            assert words == original["words"]
            following = scans(mesh, [h], later)
            sequence.append(
                dict(
                    opening=previous,
                    closing=following,
                    original=count(mesh, h, bank, later),
                )
            )
            previous, bank = following, later
        results[mode] = sequence
    return dict(digest=sha256(path.read_bytes()).hexdigest(), arms=results)


def collect():
    result = dict(control=rival(), sphere=high(4))
    assert result["sphere"] == high(6)
    result["archive"] = [archives(i) for i in (0, 1)]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    out = HERE / "probes.json.gz"
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    if args.record and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Both archived charts, two native witness forks and both Level 202 collars verified."
    )
