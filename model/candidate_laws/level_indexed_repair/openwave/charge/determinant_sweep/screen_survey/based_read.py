"""Read the mark at observer zero's first receipt; verify its two routes separately."""

from collections import Counter
import gzip
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "read.py"))


def bilateral(book, charts, sink):
    outgoing, incoming = Counter(), Counter()
    tapes = {u: bytes.fromhex(s) for u, s in book}
    assert len(tapes) == len(book)
    for u, tape in tapes.items():
        for word in tape:
            ink, side = divmod(word, 8)
            assert side < 6
            if side < 3:
                v = charts[u][0][side]
                if v != sink:
                    outgoing[u, v, ink] += 1
            else:
                v = charts[u][1][side - 3]
                incoming[v, u, ink] += 1
    assert outgoing == incoming
    return tapes


def first_lap(tapes, charts, ring, start_lane, ink):
    route = [2 * h + (start_lane ^ (i % 2)) for i, h in enumerate(ring + ring[:1])]
    assert route[0] == start_lane
    sides = {}
    for i, (u, v) in enumerate(pairwise(route)):
        issue = tapes[u][int(i != 0)]
        receipt = tapes[v][int(v < 2)]
        src, k = divmod(issue, 8)
        dest, slot = divmod(receipt, 8)
        assert src == dest == ink and k < 3 and 3 <= slot < 6
        assert charts[u][0][k] == v and charts[v][1][slot - 3] == u
        sides[u // 2, v // 2] = k
    return sides


def audit(level):
    with gzip.open(HERE / f"based{level}.json.gz", "rt") as handle:
        data = json.load(handle)
    survey = S["layout"]["Survey"](level, data["drain"])
    trials = list(survey.based())
    pairs = survey.pairs()
    changed = [*pairs[4][0], pairs[5][0][0]]
    alternate = S["twist"](survey, changed)
    charts = {int(u): v for u, v in data["charts"].items()}
    sink = 2 * len(survey.faces)
    from_other = 0
    total = [0, 0]
    prev = [0, 0]
    for (added, ring), trial in zip(trials, data["rows"], strict=True):
        assert added == trial["added"]
        sides = {}
        for sense in (1, -1):
            if not ring:
                assert not trial["arms"]
                break
            arc = ring if sense == 1 else [ring[0], *ring[:0:-1]]
            for name, marks, stopped in (
                ("original", (1, 2), False),
                ("swap", (2, 1), False),
                ("blind", (1, 1), False),
                ("stop", (1, 2), True),
            ):
                tapes = bilateral(trial["arms"][f"{sense}/{name}"], charts, sink)
                if stopped:
                    assert len(tapes) == 4 and sum(map(len, tapes.values())) == 4
                    assert tapes[0][0] % 8 < 3 and len(tapes[0]) == 1
                    continue
                # The result is readable on *one* local credit, after the
                # launcher's own issue; it never relies on a missing return.
                assert tapes[0][0] % 8 < 3 and tapes[0][1] % 8 >= 3
                detected = tapes[0][1] >> 3
                assert detected == marks[len(ring) % 2]
                if sense == 1 and name == "original":
                    from_other += int(detected == 2)
                for origin in (0, 1):
                    for edge, side in first_lap(
                        tapes, charts, arc, origin, marks[origin]
                    ).items():
                        assert sides.setdefault(edge, side) == side
        edges = list(pairwise(ring + ring[:1]))
        nominal = sum(3 + 2 * (sides[u, v] - sides[v, u]) for u, v in edges)
        residues = [nominal % 6, (nominal + sum(alternate[e] for e in edges)) % 6]
        assert all(s % 2 == len(ring) % 2 for s in residues)
        delta = [S["signed_six"](s - p) for s, p in zip(residues, prev, strict=True)]
        n = len(set(added) & survey.defects)
        assert delta == [n, n - 2 * len(set(added) & set(changed))]
        total = [t + a for t, a in zip(total, delta, strict=True)]
        prev = residues
    assert total == [12, 6]
    return dict(
        loops=len(trials) - 1,
        other=from_other,
        local=len(trials) - 1 - from_other,
        longest=max(len(r) for _, r in trials),
        total=total,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        print(level, audit(level))
