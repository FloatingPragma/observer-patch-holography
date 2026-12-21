"""Recover the hidden Duet journal at 0 using just the three neighbouring panels."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..openwave.histories import distances
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
RIM = (6, 1, 4)  # panel order by port at home 0
HORIZON = 4


def experiment(graph, *, phase=4, veto=None):
    """Positive free branches on the adjacent cancellation opening. All keys occur once."""
    loads = np.ones(20, int)
    loads[:2] = [0, 2]
    law = duet.ExponentialRepair(loads, *graph)
    law.reserve2.fill(6)
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    ticks = [0] * 20
    last = [None] * 20
    records = {}

    def ask(kind, address, bit, *detectors):
        index = address if kind == "face" else law.mesh.pair.tolist().index(sorted(address))
        event = duet.Opportunity(kind, index, bit)
        homes = law.actors(event)
        answers = ["ready"] * len(homes)
        if kind == "face":
            answers[homes.index(0)] = "wait"
        elif address == veto:
            answers[-1] = "wait"
        row, reports = law.compare(
            event, recorded_choices=[dict(answer=a) for a in [*answers, *detectors]]
        )
        key = f"{kind}-{index}-1"
        assert key not in records
        for r in reports:
            labels = {"readiness": ["ready", "wait"], "work": duet.LEVELS, "phase": range(5)}
            assert r.pop("probabilities")[labels[r["kind"]].index(r["answer"])] > 0
        parents = sorted({last[i] for i in homes if last[i] is not None})
        for home, answer in zip(homes, answers, strict=True):
            ticks[home] += answer == "ready"
            last[home] = key
        records[key] = dict(
            row, parents=parents, homes=list(homes), ticks=[ticks[i] for i in homes], answers=reports
        )

    ask("load", (0, 1), 1, 3, 3, phase, 4)
    ask("face", 0, 0)
    ask("reserve", (0, 6), 0)
    ask("reserve", (1, 2), 0)
    ask("reserve", (2, 9), 0)
    ask("reserve", (9, 19), 0)
    ask("load", (13, 18), 0)
    assert all(law.load == 1) and max(abs(law.cycles.T @ law.electric)) == 1
    return records


def join(pages):
    out = {}
    for page in pages:
        for key, value in page.items():
            if out.setdefault(key, value) != value:
                raise ValueError("Conflicting public copies")
    return out


def deliver(records, peers):
    """Generate the complete target. Withhold home 0 from the decoder."""
    initial = [{k: row for k, row in records.items() if i in row["homes"]} for i in range(20)]
    pages = [initial]
    for _ in range(HORIZON):
        old = pages[-1]
        pages.append([join([old[i], *(old[j] for j in peers[i])]) for i in range(20)])
    assert all(p == records for p in pages[-1])
    return pages


def panel(pages, rim=RIM, through=HORIZON):
    # Serialise each slot by public key so it conveys no replay order.
    return {i: [dict(sorted(level[i].items())) for level in pages[:through]] for i in rim}


def recover(view):
    """No graph, interior stream, event count or replay order is supplied here."""
    if set(view) != set(RIM) or any(len(v) != HORIZON for v in view.values()):
        raise ValueError("Incomplete panel")
    direct = join([v[0] for v in view.values()])
    own = {k: row for k, row in direct.items() if 0 in row["homes"]}
    # Consecutive questions at 0 are chained even if a wait repeats a tick.
    stream = []
    unseen = set(own)
    while unseen:
        available = [k for k in unseen if unseen.isdisjoint(own[k]["parents"])]
        if len(available) != 1:
            raise ValueError("The local predecessors do not give one history")
        stream.append(available[0])
        unseen.remove(available[0])
    history = [own]
    marks = {k: [0, []] for k in own}
    for r in range(HORIZON):
        imports = [view[i][r] for i in RIM]
        current = join([history[-1], *imports])
        for k in current.keys() - history[-1].keys():
            marks[k] = [r + 1, [i for i in RIM if k in view[i][r]]]
        history.append(current)
    return stream, history, marks


def coverage(graph, peers):
    """Audit all legal witness sets, including the five-party comparisons."""
    mesh, _, _ = graph
    incident = [(int(mesh.port[i]), int(a + b)) for i, (a, b) in enumerate(mesh.pair) if 0 in (a, b)]
    assert sorted(incident) == [(0, 6), (1, 1), (5, 4)]
    law = duet.ExponentialRepair(np.ones(20, int), *graph)
    groups = [tuple(map(int, pair)) for pair in mesh.pair] + law.face_homes
    d = distances(peers)
    assert all(any(i in RIM for i in group) for group in groups if 0 in group)
    # At the last version two complete imports cover every possible packet.
    for group in groups:
        hops = sorted(min(d[i][h] for h in group) for i in RIM)
        assert hops[1] <= HORIZON - 1
    for i in RIM:
        assert any(min(d[i][h] for h in group) == HORIZON for group in groups)
    # Lean's outward orientation. Stop every route before it re-enters the root.
    seeds = {i: (1, slot) for slot, i in enumerate(RIM)}
    marks = dict(seeds)
    for _ in range(19):
        for i, (stamp, slot) in list(marks.items()):
            for j in peers[i]:
                if j:
                    marks[j] = min(marks.get(j, (20, 3)), (stamp + 1, slot))
    for j in range(1, 20):
        target = min((1 + d[i][j], slot) for slot, i in enumerate(RIM))
        assert marks[j] == target and marks[j][0] == d[0][j]
        predecessor = any(
            i and (marks[i][0] + 1, marks[i][1]) == target for i in peers[j]
        )
        assert predecessor == (j not in seeds)
    return d, len(groups)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    peers = [np.flatnonzero(row < 0).tolist() for row in graph[1] @ graph[1].T]
    d, groups = coverage(graph, peers)
    records = experiment(graph)
    pages = deliver(records, peers)
    stream, recovered, marks = recover(panel(pages))
    assert recovered == [level[0] for level in pages]
    assert stream == [k for k, row in records.items() if 0 in row["homes"]]
    for key, row in records.items():
        homes = row["homes"]
        first = min(d[0][i] for i in homes)
        arms = [i for i in RIM if 1 + min(d[i][j] for j in homes) == first]
        assert marks[key] == [first, arms]
    for two in combinations(RIM, 2):
        assert join([pages[-2][i] for i in two]) == pages[-1][0]

    gaps = []
    for address, retained, through in [
        ((0, 6), (1, 4), 1),
        ((9, 19), (6, 4), 3),
        ((13, 18), (6,), 4),
    ]:
        other = deliver(experiment(graph, veto=address), peers)
        assert panel(pages, retained, through) == panel(other, retained, through)
        original, changed = pages[through][0], other[through][0]
        assert original.keys() == changed.keys()
        key, = [k for k in original if original[k] != changed[k]]
        assert changed[key]["outcome"] == "waiting"
        gaps.append(dict(
            through=through,
            retained=list(retained),
            changed_key=key,
            alternatives=[original[key]["outcome"], changed[key]["outcome"]],
        ))

    # A wider cut conceals a fully interior detector result from active contacts.
    alt = experiment(graph, phase=0)
    def outside(rows):
        return {k: row for k, row in rows.items() if set(row["homes"]) - {0, 1}}

    assert outside(records) == outside(alt) and records != alt
    return dict(
        root=0,
        opening_loads=[0, 2] + [1] * 18,
        ordered_panel=list(RIM),
        witness_sets=groups,
        active_stream=stream,
        own_ticks=[records[k]["ticks"][0] for k in stream],
        first_version_and_all_suppliers=marks,
        counts=[len(page) for page in recovered],
        recovered_sha256=sha256(json.dumps(recovered, sort_keys=True).encode()).hexdigest(),
        missing_arms=gaps,
        internal_phase_with_identical_exterior=[4, 0],
    )


def verify():
    out = collect()
    if not same(out, json.loads(RECEIPT.read_text())):
        raise ValueError("Duet interface result changed")
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
