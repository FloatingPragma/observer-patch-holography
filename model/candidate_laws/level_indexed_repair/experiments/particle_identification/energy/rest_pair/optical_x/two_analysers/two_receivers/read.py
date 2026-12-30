"""Read the two receivers' paid answers, including unresolved and silent controls."""

from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
WITNESS = run_path(str(HERE / "witness.py"))
STATIONS = (
    (32676876, 32670739, (32670748, 32670742), 32670739),
    (32676866, 32676871, (32676868, 32676864), 32676889),
)
X, A = 32676889, 32676894
SETTINGS = (0, *WITNESS["SETTINGS"])
SOURCES = WITNESS["SOURCES"]


def decode(chart, pages):
    # Check independently reconstructed Level 202 doors and inlet priorities.
    for key, (doors, inlet) in chart.items():
        u = int(key)
        assert doors == list(PARENT["GRID"]["peers"](u))
        assert inlet == PARENT["GRID"]["inbound"](u)
    return PARENT["scatter"](chart, pages)


def read_burst(chart, burst, mode, s):
    receivers = [STATIONS[0][0], A, STATIONS[1][0]]
    taps = {"caught": receivers, "parked": receivers[:2], "dark": []}[mode]
    assert decode(chart, burst["pages"]) == {(X, v): [s] for v in taps}
    assert [row[0] for row in burst["retired"]] == taps
    for v, ordinal, balance in burst["retired"]:
        assert balance == 2 and (ordinal == 1 if v != A else ordinal >= 2)


def read_answers(chart, pages, mode, source, p, q):
    edges = decode(chart, pages)
    expected_edges = set()
    values = []
    for idx, (question, (w, j, leaves, payee)) in enumerate(
        zip((p, q), STATIONS, strict=True)
    ):
        if question is None:
            assert str(w) not in pages
            values.append(None)
            continue
        enrolled = [i for i in (1, 2, 4, 8) if i & question] or [0, 0]
        for leaf, ink in zip(leaves, enrolled, strict=True):
            assert edges[leaf, j] == [ink]
            expected_edges.add((leaf, j))
        assert edges[j, w] == [question]
        expected_edges.update(((j, w), (w, payee)))
        arrival, outgoing = bytes.fromhex(pages[str(w)])
        assert arrival % 8 in (3, 4, 5) and outgoing % 8 in (0, 1, 2)
        assert (
            chart[str(w)][1][arrival % 8 - 3] == j
            and chart[str(w)][0][outgoing % 8] == payee
        )
        ink = outgoing >> 3
        assert edges[w, payee] == [ink]
        delivered = mode == "caught" or (mode == "parked" and idx == 0)
        assert ink == ((source if delivered else 0) | question)
        values.append(WITNESS["VOTE"]["local_answer"](outgoing))
    assert set(edges) == expected_edges
    return tuple(values)


def check():
    runs = PARENT["load"](HERE / "books.json.gz")
    original = PARENT["load"](HERE.parent / "books.json.gz")
    assert set(runs) == {f"{d}/{s}" for d, s in product((-1, 1), SOURCES)}
    audits = []
    for sense in (-1, 1):
        paired = {}
        for source in SOURCES:
            key = f"{sense}/{source}"
            chart, modes, work = (runs[key][k] for k in ("chart", "modes", "work"))
            assert work == original[key]["rows"]["0/0"]["work"]
            for stage in work:
                PARENT["scatter"](original[key]["chart"], stage)
            # One unused outer door is beyond the narrow collar. Compare every
            # actual bilateral contact under both charts, including local slots.
            narrow = runs[key]["narrow_chart"]
            assert set(narrow) == set(chart)
            for mode in ("caught", "parked", "dark"):
                rows = modes[mode]["rows"]
                read_burst(chart, modes[mode]["burst"], mode, source)
                for pages in (modes[mode]["burst"]["pages"], *rows.values()):
                    assert PARENT["scatter"](chart, pages) == PARENT["scatter"](
                        narrow, pages
                    )
                tests = (
                    list(product(SETTINGS, repeat=2))
                    if mode == "caught"
                    else [(0, 0), (3, 5)]
                )
                if mode == "caught":
                    tests += [(p, None) for p in SETTINGS] + [
                        (None, q) for q in SETTINGS
                    ]
                assert set(rows) == {f"{p}/{q}" for p, q in tests}
                values = {
                    (p, q): read_answers(chart, rows[f"{p}/{q}"], mode, source, p, q)
                    for p, q in tests
                }
                if mode == "caught":
                    for p, q in product(SETTINGS, repeat=2):
                        assert values[p, q] == (values[p, None][0], values[None, q][1])
                        paired[source, p, q] = values[p, q]
        audits.append(WITNESS["audit"](paired))
    assert audits[0] == audits[1]
    return audits[0]


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(check(), indent=2))
