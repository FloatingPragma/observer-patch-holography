"""Pass a single free grant through two physical hexagons and buy their face readings."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "mass_support/one_grant"
ONE = run_path(str(BASE / "read.py"))
LAB = run_path(str(BASE / "acquire.py"))
S, BENCH, SERVICE = (LAB[k] for k in ("S", "BENCH", "SERVICE"))
OPENINGS = (232, 240, 144, 157, 146)
PIGMENTS = {"bare": [0]*6, "single": [0, 0, 1, 0, 0, 0],
            "mixed": [0, 2, 4, 8, 16, 1]}


def layout(ring, outlet):
    """First short working stem that can feed a separate, all-working face."""
    queue = deque([[outlet]])
    seen = set(ring) | {outlet}
    while queue:
        stem = queue.popleft()
        u = stem[-1]
        neighbors = list(S.chart(u))
        if len(stem) >= 4:
            entry = neighbors.index(stem[-2])
            face = [u, neighbors[(entry + 2) % 3]]
            while len(face) < 7:
                row = list(S.chart(face[-1]))
                v = row[(row.index(face[-2]) + 1) % 3]
                if v == u:
                    break
                face.append(v)
            if len(face) == 6 and v == u and not set(face[1:]) & (set(stem) | set(ring)):
                exit_node, = set(S.chart(face[3])) - set(face)
                roster = ring + stem + face[1:] + [exit_node]
                if (len(roster) == len(set(roster)) and
                    all(not S.drain(v // 2) for v in roster) and
                    all(not S.drain(v // 2) for v in S.chart(exit_node))):
                    return stem, face, exit_node
        for nxt in sorted(neighbors):
            if nxt not in seen and not S.drain(nxt // 2):
                queue.append(stem + [nxt])
                seen.add(nxt)
    raise ValueError("No working analyzer found")


def measure(width):
    old = json.loads(gzip.decompress((BASE / "level202.json.gz").read_bytes()))
    ring, outlet = old["names"][:6], old["names"][6]
    stem, face, end = layout(ring, outlet)
    mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    inv = {idx: name for name, idx in ids.items()}
    roster = {}
    sensors = ring + face
    roots = ONE["roots"]()

    def register(u):
        if u not in roster:
            row = list(S.chart(u))
            priority = [inv[int(j)] for j in mesh.priority[ids[u]] if j >= 0]
            assert set(priority) == {v for v in row if not S.drain(v // 2)}
            assert all(mesh.near[ids[u], k] == (mesh.sink if S.drain(v // 2) else ids[v])
                       for k, v in enumerate(row))
            roster[u] = [row, priority]

    def words(b):
        out = {}
        for j in np.flatnonzero(b.credit + b.debit):
            u = inv[int(j)]
            register(u)
            out[u] = b.words(j).tobytes().hex()
        return out

    def sense(b):
        reports = []
        for u in sensors:
            j = ids[u]
            trial = S.reserve(b, {j: 2})
            S.advance_reserved(trial, {j: 2}, limit=0)
            assert SERVICE["mounted"](trial, [j]) == 0
            register(u)
            paid = int(trial.words(j)[-1])
            target = roster[u][0][paid % 8]
            if S.drain(target // 2):
                reports.append([paid, None])
            else:
                register(target)
                reports.append([paid, int(trial.words(ids[target])[-1])])
        return reports

    def price(b):
        j = ids[end]
        trial = S.reserve(b, {j: 2})
        statuses = []
        while True:
            status = SERVICE["mounted"](trial, [j])
            statuses.append(status)
            if status == 0:
                break
            assert status == 8 and len(statuses) <= 2
            S.advance_reserved(trial, {j: 1}, limit=0)
        register(end)
        paid = int(trial.words(j)[-1])
        target = roster[end][0][paid % 8]
        register(target)
        return [statuses, paid, int(trial.words(ids[target])[-1])]

    rows = []
    for opening in OPENINGS:
        for sign in (-1, 1):
            arm = [face[i * sign % 6] for i in range(4)]
            downstream = stem + arm[1:] + [end]
            for ink, markers in PIGMENTS.items():
                stock = np.zeros_like(mesh.stock)
                hand = np.zeros_like(mesh.hand)
                mask = np.zeros_like(mesh.mask)
                stock[[ids[u] for u in ring + stem[:-1] + face]] = 1
                for i, u in enumerate(ring):
                    offset = S.chart(u).index(ring[i-1])
                    hand[ids[u]] = (offset + roots[opening][i]) % 3
                    mask[ids[u]] = markers[i]
                for direction in (-1, 1):
                    for step in (1, 2):
                        u, v = face[direction*step % 6], face[direction*(step+1) % 6]
                        hand[ids[u]] = S.chart(u).index(v)
                for src, dst in zip(downstream, downstream[1:]):
                    hand[ids[src]] = S.chart(src).index(dst)
                quiet = S.Settlement(replace(mesh, stock=stock, hand=hand, mask=mask)).advance()
                assert not quiet.tape.size
                before = sense(quiet)
                for reverse in (False, True):
                    for label, src in (("source", ring[5]), ("outlet", outlet), ("dark", None)):
                        funds = [] if src is None else [ids[src]]
                        trial = S.reserve(quiet, funds)
                        S.advance_reserved(trial, funds, reverse=reverse)
                        assert trial.settled and not trial.remaining
                        rows.append(dict(opening=opening, turn=sign, ink=ink, reverse=reverse,
                                         launch=label, before=before, after=sense(trial),
                                         tickets=words(trial), price=price(trial)))
    return dict(ring=ring, stem=stem, face=face, end=end, pigments=PIGMENTS, chart=roster, runs=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    data = measure(9)
    assert data == measure(11)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data["runs"]), "two-face releases reproduced on collars nine and eleven.")
