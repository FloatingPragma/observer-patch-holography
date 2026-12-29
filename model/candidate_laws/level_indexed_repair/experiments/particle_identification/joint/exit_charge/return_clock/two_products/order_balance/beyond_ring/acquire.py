"""Drive three corresponding native permissions on a copy of each captured bank."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "continuation.py"))
S, RING, RIM = (BASE[k] for k in ("S", "RING", "RIM"))
NATIVE = BASE["ACQ"]["TRI"]["PAIR"]["NATIVE"]
PROGRAMS = {
    "A": [(3, 3)],
    "B": [(4, 4)],
    "AB": [(3, 3), (4, 4)],
    "BA": [(4, 4), (3, 3)],
    "candidate": [(3,)],
    "reference": [(8,)],
    "quiet": [()],
}


def mounting(level, width, rotation, turn):
    cold, ids, original, _ = BASE["mounting"](level, width)
    mesh = cold.a
    ring, rim = (original[i : i + 6] for i in (0, 6))
    ring, rim = (s[rotation:] + s[:rotation] for s in (ring, rim))
    chart = (
        S.chart if level == 202 else BASE["SMALL"]["check"]["mounting"]()[0].__getitem__
    )
    hands = mesh.hand.copy()
    sites = list(ring + rim)
    for i, (u, v) in enumerate(zip(ring, rim, strict=True)):
        shift = chart(u).index(v) - S.chart(RING[i]).index(RIM[i])
        hands[ids[u]] = (BASE["ACQ"]["HANDS"][i] + shift) % 3
        phase = (chart(v).index(u) - S.chart(RIM[i]).index(RING[i])) % 3
        hands[ids[v]] = phase
        sites.extend(
            chart(v)[(k + phase) % 3] for k in range(3) if S.chart(RIM[i])[k] != RING[i]
        )
    h, c, p, q = (sites[i] for i in (8, 9, 16, 19))
    hands[ids[p]] = (chart(p).index(h) + turn) % 3
    hands[ids[q]] = chart(q).index(c)
    destination = chart(p)[hands[ids[p]]]
    controlled = (*sites, destination)
    physical = {j: u for u, j in ids.items()}
    roster = {
        u: [
            [physical.get(int(v)) for v in mesh.near[ids[u]]],
            [physical[int(v)] for v in mesh.priority[ids[u]] if v >= 0],
        ]
        for u in controlled
    }
    # An enrolled payment always has a real working receiver on either sphere.
    for u, v in ((h, p), (p, destination), (q, c)):
        assert v in roster[u][0] and u in roster[v][1]
    return type(cold)(replace(mesh, hand=hands)).advance(), ids, sites, roster


def run(level, width, rotation):
    arms = {}
    for turn in (1, -1):
        cold, ids, sites, roster = mounting(level, width, rotation, turn)
        h, c, p, q = (sites[i] for i in (8, 9, 16, 19))
        cases = {}
        for name, stages in PROGRAMS.items():
            if turn == -1 and name != "A":
                continue
            base, science = cold, []
            for grants in stages:
                base, tape = BASE["next_stage"](base, ids, sites, grants)
                science.append(tape)
            panels = BASE["threshold_panel"](base, ids, sites, roster)
            fork = S.reserve(base, [ids[v] for v in (h, p, q, q)])
            attempts = []

            def pay(u):
                old = NATIVE["counts"](fork)
                code = NATIVE["mounted"](fork, [ids[u]])
                new = NATIVE["counts"](fork)
                entries = {
                    v: fork.words(ids[v])[int(old[ids[v]]) :].tobytes().hex()
                    for v in roster
                    if old[ids[v]] != new[ids[v]]
                }
                assert sum(len(x) // 2 for x in entries.values()) == int(
                    (new - old).sum()
                )
                assert code in (0, 8)
                return [code, entries]

            for u in (h, p, q):
                before = pay(u)
                assert before == [8, {}]
                S.advance_reserved(fork, [ids[u]], limit=0)
                attempts.append([before, pay(u)])
            recovery = []
            if attempts[-1][-1][0] == 8:
                S.advance_reserved(fork, [ids[q]], limit=0)
                recovery = pay(q)
                assert recovery[0] == 0
            cases[name] = dict(
                science=science, panels=panels, attempts=attempts, recovery=recovery
            )
        arms[str(turn)] = dict(sites=sites, roster=roster, cases=cases)
    return arms


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {
        name: run(lev, width, o)
        for name, lev, width, o in (
            ("202", 202, 3, 0),
            ("1", 1, None, 0),
            ("1-rotated", 1, None, 1),
        )
    }
    assert data["202"] == run(202, 6, 0)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Three registered contacts, eight preparations per mounting; both Level 202 collars reproduce."
    )
