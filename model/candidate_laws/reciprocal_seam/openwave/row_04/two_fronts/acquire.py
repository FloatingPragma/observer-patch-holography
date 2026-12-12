"""Bounded Level 202 replay for a matched pair of sharp openings."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from struct import pack
import numpy as np

from ...row_14.moving_tip import read as tip
from ....electric import repair_terms, CHARGE_THIRDS as Q

c = tip.census
HERE = Path(__file__).resolve().parent
EXAMPLE = 1446750974
RIVAL = 1446750969
LONG = 1446750917
QUIET = 1359216640
LOAD = (0, 1, 1, 1, 1, 1, 2)


def draw(seed, a, b):
    return (
        sha256(
            b"reciprocal-seam-electric\0" + pack("<4Q", seed, 0, min(a, b), max(a, b))
        ).digest()[0]
        & 1
    )


def recipe():
    assert c.digest(tip.INPUT) == tip.PIN
    tables = json.loads(tip.INPUT.read_bytes())["witnesses"]
    return sorted(
        {
            a
            for group in tables.values()
            for v in group.values()
            for e in v["contacts"]
            for a in e["owners"]
        }
    )


def location(h, key):
    i = int(np.searchsorted(h.key, np.uint64(key)))
    assert h.key[i] == key and h.core[i]
    return i


def survey(h):
    note = []
    for key in recipe():
        i = location(h, key)
        events = h.schedule(i)
        home = {v: int(h.row[v, 0]) for e in events for v in e[1:3]}
        copies = [{**home, i: x} for x in range(3)]
        moves = [0, 0]
        for _, a, b, _, _ in events:
            before = [w[a] for w in copies]
            for w in copies:
                if abs(w[a] - w[b]) == 2:
                    w[a] = w[b] = 1
            for k in [0, 1]:
                moves[k] += int(
                    (copies[k][a] - copies[k + 1][a]) != (before[k] - before[k + 1])
                )
        note.append([key, *moves])
    return note


def sample(h, fields, seed, sites):
    events = sorted({e for k in sites for e in h.schedule(location(h, k))})
    owners = sorted({v for e in events for v in e[1:3]})
    keys = {i: int(h.key[i]) for i in owners}
    home = {keys[i]: int(h.row[i, 0]) for i in owners}
    loads = home.copy()
    ledger = []
    for rank, i, j, s, t in events:
        a, b = keys[i], keys[j]
        assert a < b and h.peer[i, s] == j and h.peer[j, t] == i
        x, y = loads[a], loads[b]
        strict = abs(x - y) == 2
        assert h.row[i, 4 + s] == x + 4 * y + 16 * strict
        assert h.row[j, 4 + t] == y + 4 * x + 16 * strict
        assert rank == int.from_bytes(h.row[j, 8 + 2 * t : 10 + 2 * t], "little")
        flux = int(fields[i, s])
        assert int(fields[j, t]) == -flux
        if strict:
            loads[a] = loads[b] = 1
            q = Q[4 if draw(seed, a, b) else 5]
            assert int(fields[i, 6]) == q and fields[j, 6] == -3 - q
            assert flux == q - Q[3 * x]
        else:
            assert flux == 0
        ledger.append([rank, a, b, x, y, flux, -flux])
    return dict(
        sites=sites,
        held_single_thirds=[
            [keys[i], int(fields[i, 5])] for i in owners if home[keys[i]] == 1
        ],
        opening=sorted(home.items()),
        ledger=ledger,
    )


def acquire(folder):
    manifest = folder / "manifest.json"
    assert c.digest(manifest) == c.PIN
    m = json.loads(manifest.read_bytes())
    assert m["release"] == c.RELEASE and m["run"] == c.RUN
    for kernel, key in [("coupled", "native"), ("electric", "electric")]:
        assert m[key + "_kernel_sha256"] == c.digest(c.RS / f"coupled/{kernel}_run.cpp")
    root = folder / "material"
    h = c.History(root, m["owners"])
    fields = np.memmap(
        root / "electric.i8", mode="r", dtype="i1", shape=(m["owners"], 8)
    )
    return dict(
        release=c.RELEASE,
        manifest_sha256=c.PIN,
        seed=m["seed"],
        census_sha256=tip.PIN,
        design_sha256=c.digest(HERE / "DESIGN.md"),
        survey=survey(h),
        samples=[
            sample(h, fields, m["seed"], s) for s in ([EXAMPLE, RIVAL], [LONG], [QUIET])
        ],
    )


def compare(data, seed, source, other=None):
    home = dict(data["opening"])
    if other is not None:
        home[other] = 0
    # Unchanged home singles are omitted from the readout. An upper single
    # represents the load for the guard only.
    arms = [{i: (0, 4, 6)[x] for i, x in home.items()} for _ in range(2)]
    for k, w in enumerate(arms):
        w[source] = 6 * k
    changes = []
    later = []
    for rank, a, b, x, y, f, g in data["ledger"]:
        assert f + g == 0 and a < b
        rows = []
        for w in arms:
            p, q = w[a], w[b]
            terms = repair_terms(p, q)
            if len(terms) == 1:
                u = terms[0]
            else:
                z = 4 if draw(seed, a, b) else 5
                opts = [v for v in terms if v.left == z]
                assert len(opts) == 2 and 2 * sum(v.amplitude**2 for v in opts) == 1
                u = opts[0]
            w[a], w[b] = u.left, u.right
            rows.append(
                [LOAD[p], LOAD[q], int(u.flux), int(-u.flux), int(len(terms) > 1)]
            )
        if rows[0][-1] != rows[1][-1]:
            changes.append([rank, a, b, rows])
        elif rows[0][:2] != rows[1][:2]:
            later.append([rank, a, b, [r[:2] for r in rows]])
        if other is None and home[source] != 1:
            assert rows[home[source] // 2][:4] == [x, y, f, g]
    impacted = {source} | {j for _, a, b, _ in changes for j in (a, b)}
    final = [
        [i, *[LOAD[w[i]] for w in arms], *[Q[w[i]] for w in arms]]
        for i in sorted(impacted)
    ]
    return dict(source=source, events=changes, quiet=later, final=final)


def replay(raw):
    assert len(raw["survey"]) == 44 and [u for u, a, b in raw["survey"] if a * b] == [
        1446750916,
        1446750936,
        EXAMPLE,
    ]
    names = ["split", "long", "held"]
    result = {
        key: compare(x, raw["seed"], x["sites"][0])
        for key, x in zip(names, raw["samples"], strict=True)
    }
    result["rival"] = compare(raw["samples"][0], raw["seed"], RIVAL, EXAMPLE)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    path = HERE / "archive.json"
    if args.archive:
        numbers = json.dumps(acquire(c.DEFAULT), indent=2) + "\n"
        if args.write:
            path.write_text(numbers)
        else:
            assert numbers == path.read_text()
    elif args.write:
        raise SystemExit("Writing requires the archive.")
    result = replay(json.loads(path.read_bytes()))
    q = HERE / "openings.json"
    if args.write:
        q.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(q.read_bytes())
