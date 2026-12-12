"""Does selecting a birth change clock access or the chart?

Replay the Level 1 sphere on a 2 x 2 preparation. Hold all opening loads,
clock settings and detector seeds fixed. Control only one ballot and one offer.
"""

import argparse
import gzip
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np

from .readout import RUNS, SEED, archive, sphere_chart, matches
from ...row_29.forced_step.forced_step import native_inputs

HERE = Path(__file__).resolve().parent
KERNEL = HERE.parents[2] / "coupled"
TABLE_SHA = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"


def run_native():
    manifest = (RUNS / "manifest.json").read_bytes()
    head = json.loads(manifest)
    entry = next(r for r in head["runs"] if r["level"] == 1 and r["seed"] == SEED)
    graph, reverse, _ = archive(1)
    with np.load(RUNS / entry["archive"], allow_pickle=False) as f:
        mouths, clean = f["mouths"], f["primary_rows"]
    tables = gzip.decompress((KERNEL / "tables.bin.gz").read_bytes())
    assert sha256(tables).hexdigest() == TABLE_SHA
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, data in (
            ("neighbors", graph),
            ("reverse", reverse),
            ("mouths", mouths),
        ):
            (folder / name).write_bytes(data.tobytes())
        (folder / "tables").write_bytes(tables)
        exe = folder / "custody"
        subprocess.run(
            ["c++", "-O2", "-std=c++17", "-I", KERNEL, HERE / "custody.cpp", "-o", exe],
            check=True,
        )
        subprocess.run([exe, folder, str(SEED)], check=True)
        rows = np.fromfile(folder / "records", dtype=np.uint8).reshape(4, 80, 48)
    assert np.array_equal(rows[0], clean)
    meta = dict(
        release=head["release"],
        seed=SEED,
        manifest_sha256=sha256(manifest).hexdigest(),
        archive_sha256=entry["archive_sha256"],
        tables=TABLE_SHA,
    )
    return meta, graph, reverse, rows


def service(chart, graph, records):
    """Independent priority, matching, proposal and custody reconstruction."""
    ballot = [int.from_bytes(row[14:22].tobytes(), "little") for row in records]
    assert len(set(ballot)) == len(ballot)

    def priority(bond):
        return sorted((ballot[a] for a in bond), reverse=True)

    stock = records[:, 0].astype(int).tolist()
    pair = {}
    for a, b in sorted(chart.seams, key=priority, reverse=True):
        strict = abs(stock[a] - stock[b]) == 2
        (i,) = np.flatnonzero(graph[a] == b)
        (j,) = np.flatnonzero(graph[b] == a)
        assert records[a, 4 + i] == stock[a] + 4 * stock[b] + 16 * strict
        assert records[b, 4 + j] == stock[b] + 4 * stock[a] + 16 * strict
        if strict:
            stock[a] = stock[b] = 1
            pair[a], pair[b] = b, a
    assert np.array_equal(stock, records[:, 1])
    proposals = {}
    for a in chart.owners:
        c = (a // 4) * 4 + 3
        b = c if a != c else c - 3
        if tuple(sorted((a, b))) in chart.seams:
            proposals.setdefault(c, []).append((a, b))
    granted = [max(group, key=lambda x: ballot[x[0]]) for group in proposals.values()]
    accepted = set()
    for a, b in granted:
        if stock[a] != 1 or pair.get(a, a) < a or pair.get(b, a) != a:
            continue
        accepted.add((a, b))
    actual = {(i, int(graph[i, w[23]])) for i, w in enumerate(records) if w[22] == 1}
    assert actual == accepted
    bonds = sorted((a, b) for a, b in pair.items() if a < b)
    material = nx.Graph(bonds + list(accepted))
    maximum = max(map(len, nx.connected_components(material)))
    assert maximum <= 3
    return granted, bonds, maximum


def step(chart, sender, receiver):
    """Response on the oriented receiver to one unit on the sender."""
    i, j = (chart.seams.index(x) for x in (sender, receiver))
    return -sum(
        (
            Q(chart.curl[f].get(i, 0) * chart.curl[f].get(j, 0), 9) / area
            for f, area in enumerate(chart.areas)
        ),
        Q(0),
    )


def compare(graph, reverse, rows):
    trials, proposals = [], []
    for mask, w in enumerate(rows):
        assert np.array_equal(w[:, 0], rows[0, :, 0])
        ports, _ = native_inputs(graph, reverse, w)
        enrollment = np.zeros_like(graph, dtype=bool)
        for owner, entries in enumerate(ports):
            for i, _ in entries:
                enrollment[owner, i] = True
        chart = sphere_chart("Level 1", "paired", graph, reverse, enrollment)
        grant, births, size = service(chart, graph, w)
        proposals.append(grant)
        assert (9, 11) in grant
        assert sum(chart.areas) == 40
        (source,) = [edge for edge in births if 10 in edge]
        assert source == ((10, 13) if mask else (10, 11))
        # Clock hand landmarks are two bookings in pi/6 units. Keep
        # a refusal as a refusal, never as a duration or a dark tick.
        veto = w[9, 22] == 8
        assert veto == (mask == 0)
        hand = (
            None
            if veto
            else dict(
                outward=int.from_bytes(w[9, 40:42].tobytes(), "little"),
                returned=int.from_bytes(w[9, 42:44].tobytes(), "little"),
                phase_bits=int(w[9, 33]),
                chart=int(w[9, 24]),
                trial=int(w[9, 29]),
            )
        )
        if not veto:
            (slot,) = np.flatnonzero(graph[11] == 9)
            assert int(w[11, 37 + slot]) == 8 + 2 * int(w[9, 31]) + int(w[9, 32])
        # A fixed transmitter and its reverse test reciprocity. The
        # independent strictly shifted word has the native three-thirds kick.
        send, receive = (9, 37), (36, 39)
        gain = step(chart, send, receive)
        assert (
            gain == step(chart, receive, send) == (Q(2, 105) if mask & 2 else Q(1, 9))
        )
        kick = 3 * step(chart, source, receive)
        assert kick == [Q(1, 3), Q(0), Q(2, 35), Q(2, 35)][mask]
        witness = nx.Graph(chart.seams)
        times = [nx.shortest_path_length(witness, 11, i) for i in (10, 13)]
        trials.append(
            dict(
                lower_11=bool(mask & 1),
                withdraw_10_offer=bool(mask & 2),
                births=births,
                effective_area_at_36_39=str(
                    next(
                        chart.areas[f]
                        for f, _ in chart.sides[chart.seams.index(receive)]
                        if chart.curl[f].get(chart.seams.index(send), 0)
                    )
                ),
                journal_distances_to_10_and_13=times,
                chart_faces=chart.faces,
                source_contrast=str(kick),
                reciprocal_gain=str(gain),
                largest_active_group=size,
                status_at_9=int(w[9, 22]),
                hand=hand,
            )
        )
    assert all(g == proposals[0] for g in proposals)
    assert trials[1]["hand"] == trials[2]["hand"] == trials[3]["hand"]
    return trials


def result():
    meta, graph, reverse, rows = run_native()
    trials = compare(graph, reverse, rows)
    tail = {
        str(r): str(
            min(1, Q(3 * 2 ** (r - 1), factorial(r // 2) * factorial((r + 1) // 2)))
        )
        for r in (8, 10, 12, 16, 20, 30)
    }
    return dict(
        release=meta,
        clock_at=[9, 11],
        reciprocal_test=[[9, 37], [36, 39]],
        trials=trials,
        independent_priority_tail=tail,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    record = result()
    if args.verify:
        if not matches(HERE / "custody.json", record):
            raise ValueError("Changed custody test")
        print(
            "Verified clock admission, priority change and reciprocal chart comparisons."
        )
    else:
        print(json.dumps(record, indent=2))
