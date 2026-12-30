"""Propagate the retained first page along each verified single-product route."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAGES = run_path(str(HERE.parent / "read.py"))
ANALYZER = HERE.parents[1] / "shared_analyzer"
ROUTES = run_path(str(ANALYZER / "read.py"))


def propagate(route, catcher, original, guard_at_catcher):
    # The preliminary drive involves A and B only. It carries neither source label.
    ink = 7 if guard_at_catcher else 3
    page = original if guard_at_catcher else (catcher, 1)
    for receiver in route[1:]:
        if receiver == ROUTES["A"]:
            # In the second mounting ONLY the final analyzer starts with label 4.
            local = 0 if guard_at_catcher else 4
        else:
            local = 0
        if local | ink == 3:
            # Every interior relay has exactly this one incoming science ticket.
            page = (receiver, 1)
        ink |= local
    return page


def check():
    load = PAGES["load"]
    pilot = load(ANALYZER / "releases.json.gz")
    original = load(PAGES["BASE"]["PAIRED"] / "books.json.gz")
    guarded = load(HERE.parent / "books.json.gz")
    controls = load(ANALYZER.parent / "controls.json.gz")
    sites, paths = original["sites"], pilot["paths"]
    weights = PAGES["VERTEX"]["signed"]["effective_meter"](sites[:12])
    analyzer, inlet, b = (ROUTES[name] for name in ("A", "INLET", "B"))
    observations = Counter()
    clock_only = Counter()
    reads = Counter()
    for key, row in pilot["cases"].items():
        prefix = {str(sites[int(i)]): s for i, s in controls[key][0]["prefix"].items()}
        marked = guarded[key]["4/joint"]
        plain = {str(sites[int(i)]): bytes(w % 8 for w in bytes.fromhex(entry[0])).hex()
                 for i, entry in marked.items()}
        assert plain == row["science"]
        ends = row["ends"]
        opposite = {weights[6 + i] for i in ends} == {-1, 1}
        for drive, comparison in row["responses"].items():
            assert set(map(int, comparison["drive"])) <= {analyzer, b}
            pages = []
            for terminal, exposure in zip(ends, comparison["shots"], strict=True):
                path = paths[terminal]
                assert path[0] == sites[6 + terminal] and path[-2:] == [inlet, analyzer]
                assert len(set(path)) == len(path) and not set(path[1:]) & set(sites[:12])
                assert not set(path[1:-1]) & {analyzer, b}
                assert not set(map(int, plain)) & set(path[1:])
                # At fixed drive, the after-meeting exposure has exactly these local histories.
                assert ROUTES["concatenate"](prefix, exposure["postvertex"]) == ROUTES["concatenate"](plain, exposure["release"])
                signal = {"out": [ROUTES["C"]], "in": [b, ROUTES["D"]], "zero": [b, analyzer, ROUTES["C"]]}[drive]
                assert exposure["release"] == ROUTES["tickets"](path + signal, pilot["chart"])
                word, (writer, date) = marked[str(terminal + 6)]
                assert len(bytes.fromhex(word)) == 1 and int(word, 16) >> 3 == 3 and writer == terminal
                src = sites[writer], date
                first = propagate(path, path[0], src, True)
                assert first == src
                assert propagate(path, path[0], src, False) == (inlet, 1)
                # Any later feedback at the analyzer preserves its already written page.
                pages.append(first)
                reads[(opposite, weights[6 + terminal], first[0])] += 1
            assert pages[0][0] != pages[1][0]
            clock_only[opposite, pages[0][1] != pages[1][1]] += 1
            observations[opposite] += 2
    assert observations == {True: 378, False: 882}
    assert all(weights[6 + sites.index(writer)] == sign for (_, sign, writer) in reads)
    print("Continuations with distinct provenance at fixed drive:", sum(observations.values()))
    print("Of these, opposite whole-unit work pairs:", observations[True])
    print("Opposite-pair comparisons distinguished by feeder date alone:", clock_only[True, True], "of 189")
    print("Analyzer-only guard, common original:", inlet, 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the causal records.")
    check()
