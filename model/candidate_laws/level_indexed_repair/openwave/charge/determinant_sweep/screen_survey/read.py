"""Read both ends of each native contact and test two lifts of the measured lane."""

from collections import Counter, deque
import gzip
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
layout = run_path(str(HERE / "layout.py"))


def trips(raw, charts, start, sink):
    """Recover a whole single-grant flight, pairing each debit to its receipt."""
    pages = {u: deque(bytes.fromhex(word)) for u, word in raw}
    assert len(pages) == len(raw)
    trace = [start]
    paid = []
    while pages.get(trace[-1]):
        u = trace[-1]
        k = pages[u].popleft()
        assert k < 3
        v = charts[u][0][k]
        if v == sink:
            # The absorber records no receipt. Such a last payment may occur
            # after the qualified first return as the free opening clears.
            paid.append(k)
            trace.append(v)
            break
        receipt = pages[v].popleft()
        assert 3 <= receipt < 6 and charts[v][1][receipt - 3] == u
        assert (v ^ u) & 1
        paid.append(k)
        trace.append(v)
    assert not any(pages.values())
    return trace, paid


def read_circuit(panel, charts, sink):
    start = panel["start"]
    if start is None:
        assert not panel["runs"]
        return [], {}
    runs = panel["runs"]
    assert not runs["blank"]
    stopped, _ = trips(runs["stop"], charts, 2 * start, sink)
    assert len(stopped) == 2
    forward = None
    sides = {}
    for sense in (1, -1):
        for lane in (0, 1):
            u = 2 * start + lane
            trace, paid = trips(runs[f"{sense}/{lane}"], charts, u, sink)
            end = next(i for i in range(1, len(trace)) if trace[i] // 2 == start)
            assert sink not in trace[: end + 1]
            circuit = [h // 2 for h in trace[:end]]
            assert len(set(circuit)) == end and trace[end] == (u ^ (end % 2))
            # First entry in the receiving book of the other lane, or first
            # receipt after the launching lane's own issue.
            books = dict(runs[f"{sense}/{lane}"])
            word = bytes.fromhex(books[trace[end]])
            ordinal = int(trace[end] == u)
            assert word[ordinal] >= 3 and all(v < 3 for v in word[:ordinal])
            for i, h in enumerate(circuit):
                e = h, circuit[(i + 1) % end]
                assert sides.setdefault(e, paid[i]) == paid[i]
            if forward is None:
                forward = circuit
            expected = forward if sense == 1 else [forward[0], *forward[:0:-1]]
            assert expected == circuit
    assert stopped[-1] // 2 == forward[1]
    return forward, sides


def twist(survey, changed):
    """Reciprocal third-turn changes. Signed divergence is -2 at all three tips modulo six."""
    delta = Counter()
    a, b, c = changed
    for start in (a, b):
        for x, y in pairwise(layout["path"](survey.corners, start, c)):
            u = survey.sides[x, y][0]
            v = survey.sides[y, x][0]
            delta[u, v] -= 2
            delta[v, u] += 2
    return delta


def signed_six(residue):
    assert residue % 6 != 3, "A half-turn between marks needs a separate sign."
    return (residue + 2) % 6 - 2


def inspect(level):
    with gzip.open(HERE / f"level{level}.json.gz", "rt") as handle:
        data = json.load(handle)
    assert data["level"] == level
    charts = {int(u): v for u, v in data["charts"].items()}
    survey = layout["Survey"](level, data["drain"])
    panels, sides = [], {}
    for panel in data["panels"]:
        circuit, observed = read_circuit(panel, charts, 2 * len(survey.faces))
        for edge, side in observed.items():
            assert sides.setdefault(edge, side) == side
        assert data["drain"] not in circuit
        panels.append((panel["kind"], panel["vertices"], circuit))
    pairs = [vertices for kind, vertices, circuit in panels if kind == "pair"]
    assert len(pairs) == 6 and {u for pair in pairs for u in pair} == survey.defects
    changed = [*pairs[4], pairs[5][0]]
    alternate = twist(survey, changed)
    cum = set()
    previous = [0, 0]
    total = [0, 0]
    pair_values = []
    readings = []
    for kind, vertices, circuit in panels:
        edges = list(pairwise(circuit + circuit[:1]))
        sums = [0, 0]
        for u, v in edges:
            k, back = sides[u, v], sides[v, u]
            step = 3 + 2 * (k - back)
            for idx, value in enumerate((step, step + alternate[u, v])):
                assert value % 2 == 1  # its cube flips the paid lane
                sums[idx] += value
            assert alternate[u, v] == -alternate[v, u]
        residues = [s % 6 for s in sums]
        assert all(s % 2 == len(edges) % 2 for s in residues)
        if kind == "cap":
            assert not (cum & set(vertices))
            cum.update(vertices)
            # Cross-check the measured oriented edges without using the
            # cap labels as an input to either phase calculation.
            boundary = {
                (survey.sides[a, b][0], survey.sides[b, a][0])
                for a in cum
                for b in survey.corners[a] - cum
            }
            assert set(edges) == boundary and len(edges) == len(boundary)
            pentagons = set(vertices) & survey.defects
            increments = [
                signed_six(s - p) for s, p in zip(residues, previous, strict=True)
            ]
            assert increments == [
                len(pentagons),
                len(pentagons) - 2 * len(pentagons & set(changed)),
            ]
            assert all(abs(v) <= 1 for v in increments)
            previous = residues
            total = [a + b for a, b in zip(total, increments, strict=True)]
            readings.append((len(edges), *increments))
        else:
            assert kind == "pair" and len(vertices) == 2 and len(edges) % 2 == 0
            assert residues == [2, (2 - 2 * len(set(vertices) & set(changed))) % 6]
            pair_values.append(residues)
    assert cum == survey.corners.keys() and not any(previous)
    assert total == [12, 6] and len(readings) == len(cum) - 2
    assert pair_values == [[2, 2]] * 4 + [[2, 4], [2, 0]]
    return dict(
        corners=len(cum),
        tours=sum(bool(n) for n, _, _ in readings),
        total=total,
        odd_returns=sum(n % 2 for n, _, _ in readings),
        pairs=pairs,
        changed=changed,
        pair_values=pair_values,
        longest=max(n for n, _, _ in readings),
        drain=data["drain"],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        print(level, inspect(level))
