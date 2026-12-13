"""Which opening does a first field change certify? Two sign records and two flags."""

import argparse
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
import json
from pathlib import Path

import networkx as nx

from .......particles.observer_census.free_modes import preparations
from ...ports.marker import read as marker
from ..detector import read as detector

HERE = Path(__file__).resolve().parent
MODES = marker.CAT.parents[1] / "modes.json"
PATH = (71, 57, 52, 1)
WITNESS = 51
HOME = 1597173456
OTHER = 163


def column(chart, source, values):
    local = deepcopy(chart)
    rows = local["chart_edges_and_initial_outward_thirds"]
    for i, v in values.items():
        rows[i][2] = v
    edges, raw = marker.history(local, {**source, "opening": values[71]}, False)
    return edges, [
        {e: Q(int(x), 9**t) for e, x in enumerate(line)} for t, line in enumerate(raw)
    ]


def paths(edges, chart):
    graph = nx.Graph()
    signs = defaultdict(list)
    for loop in chart["declared_faces_by_offset"]:
        face = []
        for x, y in zip(loop, loop[1:] + loop[:1], strict=True):
            e = edges.index(tuple(sorted((int(x), int(y)))))
            face.append((e, 1 if int(x) < int(y) else -1))
        for i, a in face:
            for j, b in face:
                if i != j:
                    graph.add_edge(i, j)
                    signs[i, j].append(-a * b)
    assert list(nx.all_shortest_paths(graph, 71, 1)) == [list(PATH)]
    assert list(nx.all_shortest_paths(graph, 71, 51)) == [[71, 57, 51]]
    assert nx.shortest_path_length(graph, 51, 1) == 2
    gains = [signs[i, j] for i, j in zip(PATH, PATH[1:])]
    assert gains == [[-1], [1], [1]] and signs[57, 51] == [-1]
    return gains


def block(tags, flags):
    # Classical two-letter table, in the order quiet, transfer.
    first, later = flags
    assert not (first & later)

    def count(ids):
        return [sum(tags[j] == t for j in ids) for t in (0, 1)]

    start = set(tags)
    answers = []
    for initial, lost in [
        (start, first),
        (start - first, later),
        (start, first | later),
    ]:
        q = count(lost)
        n = len(initial)
        u = Q(sum(q), n)
        v = Q(q[0] - q[1], n)
        different = sum(tags[i] != tags[j] for i in lost for j in lost)
        odd = Q(different, 2 * n * n)
        assert 4 * odd == u * u - v * v
        answers.append(
            dict(
                initial=count(initial),
                loss=q,
                remaining=count(initial - lost),
                fraction=str(u),
                signed=str(v),
                odd=str(odd),
            )
        )
    return answers


def audit(root=None):
    cat = json.loads(marker.CAT.read_bytes())
    modes = json.loads(MODES.read_bytes())
    fp = marker.FIELD / "manifest.json"
    layout = json.loads(fp.read_bytes())
    assert modes["manifest_sha256"] == cat["manifest_sha256"]
    assert marker.digest(fp) == cat["chart_sha256"] == modes["chart_sha256"]
    if root:
        assert marker.acquire(root) == json.loads(marker.SOURCE.read_bytes())
    sources = modes["sharp"]["strict_seams"]
    menu = preparations.witness(cat["seed"], sources)
    assert len(menu) == 64 and len(sources) == 6
    pairs = cat["all_matched_openings"]
    assert len(pairs) == 32
    by_id = {
        idx: {u["edge"]: x for u, x in zip(sources, w, strict=True)}
        for w, idx in menu.items()
    }
    assert sorted(by_id[0]) == [7, 31, 71, 114, 130, 163]
    assert all(
        by_id[0].get(i, 0) == int(t[2])
        for i, t in enumerate(layout["chart_edges_and_initial_outward_thirds"])
    )
    tags = {i: int(y[71] != 0) for i, y in by_id.items()}
    control = {i: int(y[7] != 0) for i, y in by_id.items()}
    frames = {}
    flags = [set(), set()]
    grouped = defaultdict(list)
    for i, y in by_id.items():
        edges, f = column(layout, cat["source"], y)
        frames[i] = f
        a, b = tags[i], int(y[OTHER] != 0)
        assert y[71] == -3 * a and y[OTHER] == 3 * b
        assert edges[1][1] == edges[52][1] == HOME
        assert all(f[t][e] == 0 for t in [0, 1] for e in (52, 51, 1, 105))
        assert f[1][57] == Q(a, 3) and f[2][51] == -Q(a, 27)
        assert f[2][52] == Q(a + b, 27) and f[2][1] == -Q(b, 27)
        assert f[3][1] == Q(a - 34 * b, 243)
        assert 27 * (f[2][52] + f[2][1]) == a == 27 * f[2][105]
        # These flags use the incident readings, without the source labels.
        first = f[2][52] > Q(1, 18)
        late = f[3][1] > Q(1, 486)
        if first:
            flags[0].add(i)
        if late:
            flags[1].add(i)
        assert (first + late) == a
        grouped[a, b].append(i)
    assert all(len(v) == 16 for v in grouped.values())
    assert len(flags[0]) == len(flags[1]) == 16
    # Check one common response on every signed contact, not only the first.
    for on, off in pairs:
        assert tags[on] and not tags[off]
        assert all(by_id[on][i] == by_id[off][i] for i in by_id[on] if i != 71)
        for t in range(4):
            assert all(
                frames[on][t][j] - frames[off][t][j] == frames[40][t][j]
                for j in range(len(edges))
            )
    assert all(x == 0 for row in frames[17] for x in row.values())
    # Recheck both reciprocal records at the archived receivers on shot zero.
    lines = (marker.FIELD / "ticks.ndjson").read_text().splitlines()
    old = []
    for t, row in enumerate(map(json.loads, lines[:4])):
        assert t == row["tick"]
        got = [Q(int(z, 16), 9**t) for z in row["outward_numerators_hex"]]
        assert got == [-Q(int(z, 16), 9**t) for z in row["peer_numerators_hex"]]
        assert got == [frames[0][t][i] for i in (51, 1)]
        old.append(got)
    assert len(old) == 4
    h2 = -old[3][1] / old[2][0]
    assert h2 == Q(1, 9)
    measured = block(tags, flags)
    unrelated = block(control, flags)
    assert [x["odd"] for x in measured] == ["0"] * 3
    assert [x["odd"] for x in unrelated] == ["1/64", "1/36", "1/16"]
    # The local marker makes noisy individual records. Even a single
    # selected neutral arrival can occur on either sharp transfer label.
    finger = {}
    for tag, change in (("Near", old[2][0]), ("Far", old[3][1])):
        hit, quiet = marker.trigger(change), marker.trigger(0)
        assert min(hit) > 0 and min(quiet) > 0 and max(hit) < 1 and max(quiet) < 1
        finger[tag] = dict(active=marker.numbers(hit), quiet=marker.numbers(quiet))
    prior = detector.HERE / "record.json"
    assert json.loads(prior.read_bytes())["certificate"] == detector.certificate()
    return dict(
        release=cat["release"],
        run=cat["run"],
        manifest=cat["manifest_sha256"],
        archive_trace=cat["trace_sha256"],
        prefix_sha256=marker.digest(marker.FIELD / "ticks.ndjson"),
        aperture=cat["chart_sha256"],
        modes=marker.digest(MODES),
        catalogue=marker.digest(marker.CAT),
        detector=marker.digest(prior),
        pulse=cat["source"],
        home=HOME,
        signs=paths(edges, layout),
        chain=[(i, edges[i], str(frames[40][t][i])) for t, i in enumerate(PATH)],
        side=[WITNESS, edges[WITNESS]],
        observed=[[str(x) for x in row] for row in old],
        step_squared=str(h2),
        groups=[
            dict(active=a, other=b, shots=sorted(ids))
            for (a, b), ids in sorted(grouped.items())
        ],
        first=sorted(flags[0]),
        second=sorted(flags[1]),
        source_tag=measured,
        unrelated=unrelated,
        marker=finger,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    out = json.dumps(audit(args.mounted), indent=2) + "\n"
    path = HERE / "record.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("Verified both archived records and all 64 openings.")
