"""Read local current changes on one reversible path at a time."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from math import comb, log
from pathlib import Path
from struct import pack

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from ..quantum_words import survey

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
RUNS = RS / "runs"
LEVELS = {
    "level1": "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "level2": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    **survey.PRIOR["manifests_sha256"],
}
RELEASE = "20261203-electric-seams-v1"
HOME = 1597151118
PORTS = survey.HERE / "ports.json"
PANEL = HERE / "panel.json"
SCAN = HERE / "readings.json"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def authenticate(folder):
    path = folder / "manifest.json"
    assert digest(path) == LEVELS[folder.name]
    data = json.loads(path.read_text())
    assert data["release"] == RELEASE and data["run"] == folder.name
    assert digest(RS / "coupled/electric_run.cpp") == data["electric_kernel_sha256"]
    assert digest(RS / "coupled/coupled_run.cpp") == data["native_kernel_sha256"]
    return data


def small(level, archive):
    entry = json.loads((RUNS / "manifest.json").read_text())["runs"][level - 1]
    path = RUNS / entry["archive"]
    assert digest(path) == entry["archive_sha256"]
    with np.load(path) as z:
        rows, neighbors, electric = (
            z[k] for k in ("primary_rows", "neighbors", "electric")
        )
    assert sha256(rows.tobytes()).hexdigest() == entry["primary_rows_sha256"]
    ehash = entry["electric_summary"]["electric_sha256"]
    assert sha256(electric.tobytes()).hexdigest() == ehash
    if archive:
        folder = archive / f"level{level}"
        assert (
            authenticate(folder)["electric_sha256"]
            == digest(folder / "material/electric.i8")
            == ehash
        )
    return {
        a: [
            int(rows[a, 0]),
            neighbors[a].tolist(),
            electric[a].tolist(),
            bool(rows[a, 2] == 2),
        ]
        for a in range(len(rows))
    }


def sample(archive):
    ports = json.loads(PORTS.read_text())["rows"]
    assert len(ports) == 378
    result = []
    for name in survey.PRIOR["manifests_sha256"]:
        run = archive / name
        man = authenticate(run)
        assert survey.acquire(run) == ports
        folder = run / "material"
        assert (
            digest(folder / "electric-summary.json")
            == man["files"][name + "/material/electric-summary.json"]["sha256"]
        )
        summary = json.loads((folder / "electric-summary.json").read_text())
        n = man["owners"]
        assert summary["electric_sha256"] == man["electric_sha256"]
        assert summary["shot"] == 0 and summary["seed"] == 2026120202
        assert (folder / "electric.i8").stat().st_size == n * 8
        keys = np.memmap(folder / "keys.u64", mode="r", dtype="<u8", shape=(n,))
        rows = np.memmap(folder / "rows.u8", mode="r", dtype="u1", shape=(n, 48))
        electric = np.memmap(folder / "electric.i8", mode="r", dtype="i1", shape=(n, 8))
        panel = []
        for u, triples in ports:
            i = int(np.searchsorted(keys, np.uint64(u)))
            assert keys[i] == u
            r = electric[i].tolist()
            for k, (_, _, status) in enumerate(triples):
                assert (status == 3) == (r[k] == -128)
            panel.append([u, int(rows[i, 0]), r])
        result.append(panel)
    assert result[0] == result[1]
    return dict(
        manifests=survey.PRIOR["manifests_sha256"],
        ports_sha256=digest(PORTS),
        rows=result[0],
    )


def deposited():
    data = json.loads(PANEL.read_text())
    assert data["ports_sha256"] == digest(PORTS)
    assert data["manifests"] == survey.PRIOR["manifests_sha256"]
    surveyed = json.loads(PORTS.read_text())["rows"]
    out = {}
    for (u, load, e), (v, triples) in zip(data["rows"], surveyed, strict=True):
        assert u == v
        out[u] = [
            load,
            [item[0] for item in triples],
            e,
            any(status == 1 for _, _, status in triples),
        ]
    return out


def single(seed, u):
    # The same rejection sampling as electric_run.cpp, sharp shot zero.
    j = 0
    while True:
        r = sha256(
            b"reciprocal-seam-electric-stock\0" + pack("<4Q", seed, 0, u, j)
        ).digest()[0]
        if r < 255:
            return 1 + r % 5
        j += 1


def check(rows, seed):
    graph = {}
    labels = {}
    booked = []
    external = 0
    field = {}
    for u, (load, nbr, e, formed) in rows.items():
        assert len(nbr) == 3 and len(e) == 8
        assert sum(i for i in e[:3] if i != -128) == e[6] - e[5]
        if load == 1:
            label = single(seed, u)
            assert CHARGE_THIRDS[label] == e[5] == e[6]
        else:
            assert e[5] == (0 if load == 0 else -3)
            label = ({0: 4, -3: 5} if formed else {0: 0, -3: 6})[e[6]]
            if not formed:
                assert e[6] == e[5]
        labels[u] = label
        graph[u] = []
        for k, v in enumerate(nbr):
            if v not in rows:
                continue
            other = rows[v][2]
            t = rows[v][1].index(u)
            if e[k] == -128:
                assert other[t] == -128
                continue
            assert other[t] == -e[k]
            graph[u].append(v)
            field[u, v] = e[k]
        k = e[7]
        if k == -128:
            assert e[3:5] == [-128, -128]
        elif nbr[k] in rows:
            v = nbr[k]
            peer = rows[v][2]
            assert v in graph[u] and peer[7] == rows[v][1].index(u)
            if rows[v][0] == 1:
                peer_label = single(seed, v)
            elif rows[v][3]:
                peer_label = {0: 4, -3: 5}[peer[6]]
            else:
                peer_label = {0: 0, -3: 6}[peer[6]]
            term = swap_term(labels[u], peer_label, e[k])
            assert term.flux == e[3] == -peer[3] and e[4] == e[k] == -peer[4]
            if u < v:
                booked.append([u, v, e[3] - e[4]])
        else:
            external += 1
    return graph, labels, field, booked, external


def routes(graph, root):
    queue = [root]
    paths = {root: ()}
    for v in queue:
        for u in graph[v]:
            if u not in paths:
                paths[u] = ((u, v),) + paths[v]
                queue.append(u)
    return paths


def apply(labels, field, u, v):
    term = swap_term(labels[u], labels[v], field[u, v])
    delta = term.flux - field[u, v]
    labels[u], labels[v] = term.left, term.right
    field[u, v] = term.flux
    field[v, u] = -term.flux
    return delta


def rotate(labels, field, paths, sites):
    # Exchange the first single successively with each other single.
    # Intermediate stocks on the connecting tree path are restored.
    start = sites[0]
    for v in sites[1:]:
        path = list(paths[v])
        tail = list(paths[start])
        while path and tail and path[-1] == tail[-1]:
            path.pop()
            tail.pop()
        chain = path + [(b, a) for a, b in reversed(tail)]
        for edge in chain + chain[-2::-1]:
            apply(labels, field, *edge)


def decode(changes):
    # No route, incoming charge or absolute pedestal is needed.
    candidates = [[x + offset for x in changes] for offset in (-3, 0, 1)]
    return [word for word in candidates if all(x in (-3, 0, 1) for x in word)]


def scan(labels, field, paths, sites):
    before = labels.copy(), field.copy()
    changes = []
    lengths = []
    for u in sites:
        path = paths[u]
        lengths.append(len(path))
        if not path:
            changes.append(0)
            continue
        last = path[-1]
        base = field[last[::-1]]
        for a, b in path:
            apply(labels, field, b, a)
        changes.append(field[last[::-1]] - base)
        for a, b in reversed(path):
            apply(labels, field, b, a)
        assert field[last[::-1]] == base
    assert (labels, field) == before
    return dict(
        outward_changes=changes, exchanges=2 * sum(lengths), max_one_way=max(lengths)
    )


def capacity(symbols):
    a, b, c = (symbols.count(x) for x in (-3, 0, 1))
    return comb(a + b + c, a) * comb(b + c, b)


def compare(rows, seed, home):
    graph, labels, field, booked, external = check(rows, seed)
    readers = [home, graph[home][0]]
    paths = {u: routes(graph, u) for u in readers}
    assert paths[home].keys() == paths[readers[1]].keys()
    sites = sorted(u for u in paths[home] if rows[u][0] == 1)
    real = [CHARGE_THIRDS[labels[x]] for x in sites]
    size = capacity(real)
    assert len(set(real)) == 3
    data = {}
    for name in ("original", "rotated"):
        if name == "rotated":
            rotate(labels, field, paths[home], sites)
        outputs = {}
        for u in readers:
            reading = scan(labels, field, paths[u], sites)
            words = decode(reading["outward_changes"])
            assert words == [real if name == "original" else real[-1:] + real[:-1]]
            outputs[str(u)] = reading
        data[name] = outputs
    return dict(
        owners=len(rows),
        component=len(paths[home]),
        readers=readers,
        original_singles=sites,
        inventory=dict(sorted(Counter(map(str, real)).items())),
        messages=str(size),
        nats_per_region_owner=log(size) / len(rows),
        booked_inside=booked,
        booked_ends_outside=external,
        scans=data,
    )


def run(archive=None):
    if archive:
        assert sample(archive) == json.loads(PANEL.read_text())
    results = {
        f"level{level}": compare(small(level, archive), 2026120113, 0)
        for level in (1, 2)
    }
    results["level202_panel"] = compare(deposited(), 2026120202, HOME)
    central = RUNS / "level202-r7904/level202-central.json"
    record = json.loads(central.read_text())
    assert (
        digest(central)
        == authenticate(central.parent)["files"][
            "level202-r7904/level202-central.json"
        ]["sha256"]
    )
    assert (
        int(record["observer_native_address"]) - int(record["key_offset_base"]) == HOME
    )
    return dict(
        release=RELEASE,
        manifests=LEVELS,
        selection_sha256=digest(HERE / "DESIGN.md"),
        electric_reader_sha256=digest(RS / "electric.py"),
        observed_origins=record["origin_count"],
        observed_version=record["last_exact_version"],
        comparison=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    if args.create:
        if not args.archive:
            parser.error("Creation requires the mounted archive")
        if not PANEL.exists():
            PANEL.write_text(
                json.dumps(sample(args.archive), separators=(",", ":")) + "\n"
            )
    result = run(args.archive)
    if args.create:
        with SCAN.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    else:
        assert result == json.loads(SCAN.read_text())
    for name, report in result["comparison"].items():
        print(
            name,
            report["component"],
            report["inventory"],
            len(report["booked_inside"]),
            report["nats_per_region_owner"],
        )
