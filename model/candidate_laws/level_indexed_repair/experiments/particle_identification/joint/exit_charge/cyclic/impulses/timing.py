"""Strict containment obstructions and exact feasible dates for local tick rules."""

from graphlib import CycleError, TopologicalSorter
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
C = runpy.run_path(str(HERE / "continuing.py"))
WITNESS = HERE / "dates.json"


def intervals(data, paths):
    """Use paid paths for strict order only. Index suffixes in each local journal."""
    ring = data["ring"]
    logs = [bytearray() for _ in ring]
    result = []
    for j, (path, frame) in enumerate(zip(paths, data["frames"], strict=True), 1):
        for i, u in enumerate(ring):
            before = len(logs[i])
            logs[i].extend(bytes.fromhex(frame.get(str(u), "")))
            credits = [k for k, w in enumerate(logs[i]) if w >= 3]
            here = [k for k in credits if k >= before]
            hits = [k for k, v in enumerate(path) if k and v == u]
            assert len(here) == len(hits)
            for n, (a, b) in enumerate(zip(hits, hits[1:]), 1):
                start = len(credits) - len(hits) + n
                result.append((j, a, b, i, start, bytes(logs[i][:here[n] + 1])))
    return result


def keys(rows, length, phase):
    return [(i, n % 3 if phase else None, log[-length:]) for _, _, _, i, n, log in rows]


def obstruction(rows, length, phase):
    """An edge requires the outer class to have a strictly longer period."""
    labels = keys(rows, length, phase)
    graph = TopologicalSorter()
    proof = {}
    for i, (j, a, b, *_) in enumerate(rows):
        for k, (flight, x, y, *_) in enumerate(rows):
            if flight == j and a < x < y < b:
                graph.add(labels[i], labels[k])
                proof[labels[i], labels[k]] = (j, a, b, x, y)
    try:
        tuple(graph.static_order())
    except CycleError as error:
        chain = error.args[1][::-1]
        assert chain[0] == chain[-1]
        return [proof[left, right] for left, right in zip(chain, chain[1:])]
    return []


def segments(rows):
    # The unlisted events between successive endpoints can be inserted in order.
    cuts = sorted({(j, p) for j, a, b, *_ in rows for p in (a, b)})
    return [(j, x, y) for (j, x), (k, y) in zip(cuts, cuts[1:]) if j == k]


def propose(rows, labels):
    """Optional witness search only. The reader below uses exact integer arithmetic."""
    import numpy as np
    from scipy.optimize import linprog

    gaps = segments(rows)
    names = list(dict.fromkeys(labels))
    matrix = [
        [int(f == j and a <= x and y <= b) for f, x, y in gaps]
        + [-int(key == name) for name in names]
        for (j, a, b, *_), key in zip(rows, labels, strict=True)
    ]
    sol = linprog(np.ones(len(gaps) + len(names)), A_eq=matrix, b_eq=np.zeros(len(rows)),
                  bounds=(1, None))
    assert sol.success
    return [int(round(x)) for x in sol.x[:len(gaps)]]


def verify(rows, labels, witness):
    gaps = segments(rows)
    assert len(gaps) == len(witness) and all(type(w) is int and w > 0 for w in witness)
    periods = {}
    for (j, a, b, *_), label in zip(rows, labels, strict=True):
        dt = sum(w for (f, x, y), w in zip(gaps, witness, strict=True)
                 if f == j and a <= x and y <= b)
        assert dt > 0 and periods.setdefault(label, dt) == dt
    return len(periods)


def read(data, collectors):
    paths = [
        C["OLD"]["flight"](frame, data["roster"], data["ring"][s], collectors)
        for s, frame in zip(data["sources"], data["frames"], strict=True)
    ]
    return intervals(data, paths)


def check(generate=False):
    load = C["load"]
    big = load(C["LAB"] / "books.json.gz")
    small = load(HERE / "serial.json.gz")["small"]
    rows = {
        "202": read(big, set(load(C["LAB"] / "tasks.json.gz")["collectors"])),
        "1": read(small, set(small["collectors"])),
    }
    cuts = [(i, a, b, n) for j, a, b, i, n, _ in rows["202"] if j == 68 and i < 2]
    assert set(cuts) == {
        (0, 1, 3, 53), (0, 3, 5, 54), (0, 5, 11, 55), (0, 11, 43, 56),
        (1, 2, 12, 55), (1, 12, 40, 56), (1, 40, 42, 57),
    }
    dates = {} if generate else json.loads(WITNESS.read_text(encoding="utf-8"))
    results = {}
    for name, size, phase in (("202", 9, False), ("1", 5, False), ("202", 3, True), ("1", 3, True)):
        tests = rows[name]
        cycle = obstruction(tests, size - 1, phase)
        assert cycle
        labels = keys(tests, size, phase)
        key = f"{name}/{size}"
        if generate:
            dates[key] = propose(tests, labels)
        results[key] = verify(tests, labels, dates[key]), cycle
    if generate:
        with WITNESS.open("x", encoding="utf-8") as file:
            json.dump(dates, file)
            file.write("\n")
    return results


if __name__ == "__main__":
    import sys
    if not __debug__ or sys.argv[1:] not in ([], ["--generate"]):
        raise SystemExit("Enable assertions. --generate searches for missing witnesses.")
    for key, result in check(bool(sys.argv[1:])).items():
        print(key, result)
