"""Decode catch identities, vacancy assays and direct-deposit controls."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
previous = run_path(str(HERE.parent / "read.py"))
lab = previous["lab"]
clock = previous["old"]
load = lab["source"]["r"]["load"]
track = previous["read_route"]
C, L = lab["C"], lab["L"]


def check(mode, rows, earlier, shot):
    reverse = mode == "opposite"
    opening = clock["start"](mode, shot["launch"])
    results = {}
    assert rows.keys() == earlier.keys() == lab["programs"].keys()
    for key, (old, (first, branches)) in rows.items():
        assert old == earlier[key][0] and first == earlier[key][1][str(C)]
        ready, _, _ = clock["replay"](opening, lab["programs"][key], old, reverse)
        flight, real = track(ready, C, first, reverse)
        stop = flight[-1]
        assert lab["working"](stop) and stop not in ready[0]
        # One direct grant at an empty working site settles without an issue.
        direct = (ready[0] | {stop}, ready[1])
        assert real[0] == direct[0] and branches.keys() == {"routed", "direct"}
        outcomes = []
        for arm, base in (("routed", real), ("direct", direct)):
            words, empty, loaded = branches[arm]
            second, after = track(base, L, words, reverse)
            end = second[-1]
            assert end not in base[0] and lab["working"](end) and not empty
            assay, _ = track(after, end, loaded, reverse)
            assert len(assay) >= 2 and after[0] == base[0] | {end}
            outcomes.append((end, len(second) - 1))
        results[key] = (stop, *outcomes)
    a, b, d = (results[key] for key in ("U", "B", "D"))
    assert a[0] == b[0] == 32674371 and d[0] == 32674399
    assert [a[1], b[1], d[1]] == [(33360951, 9), (32674399, 47), (32674371, 9)]
    assert [a[2], b[2], d[2]] == [(33360951, 13), (33360951, 15), (32674371, 25)]
    assert len({results[k][1][0] for k in ("W", "T")}) == 2
    assert results["TT"][1][0] == results["LR"][1][0]
    assert all(lab["source"]["r"]["Q"].get(v[1][0], 0) == 0 for v in results.values())
    # Can a readout of just these second stopping sites fit all seven labels?
    for which in (1, 2):
        labels = {k: row[which][0] for k, row in results.items()}
        possible = previous["prices"](labels, range(7))
        assert bool(possible) == (which == 1)
    print(mode, "U/B/D at second stop", a[1], b[1], d[1], "direct", a[2], b[2], d[2])


def main():
    shots = load(lab["zero"].parent / "parts.json.gz")
    old = load(HERE.parent / "books.json.gz")
    new = load(HERE / "books.json.gz")
    assert shots.keys() == new.keys() == old.keys() and len(new) == 4
    for mode, rows in new.items():
        check(mode, rows, old[mode], shots[mode])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
