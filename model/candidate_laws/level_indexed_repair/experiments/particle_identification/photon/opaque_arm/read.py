"""Check contact, output and no-contact witnesses from both ends of every ticket."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LOSS = runpy.run_path(str(HERE.parent / "loss/read.py"))
load, pairs, incoming = (LOSS[k] for k in ("load", "tickets", "incoming"))
SECTORS = (2, 4)
GATE = (2011, 2019)
COUNTER = (167, 1601)
MARKER = {2014: 2011, 2022: 2019, 162: 167, 1606: 1601}


def check_rows():
    data = load(HERE / "books.json.gz")
    guide = load(HERE.parent / "angular_aperture/books.json.gz")
    cases, r = data["cases"], data["rosters"]
    outcomes = {}
    for key, row in cases.items():
        _, mask, port = key.rsplit("/", 2)
        mask, port = int(mask), int(port)
        science, closed = row["science"], row["closed"]
        paid = pairs(science, r)
        assert all(closed[u].startswith(v) for u, v in science.items())
        assert pairs(closed, r) == paid + Counter(MARKER.items())
        for sender, watcher in MARKER.items():
            assert incoming(closed, r, watcher) == incoming(science, r, watcher) + [sender]
        if key.startswith("dark"):
            assert not science
            continue
        sector, sense = map(int, key.split("/")[:2])
        arm = SECTORS.index(sector)
        survived = (mask >> arm) & 1
        other = GATE[1-arm]
        assert incoming(closed, r, other) == [[2014, 2022][1-arm]]
        assert len(incoming(science, r, GATE[arm])) == 1
        assert sum(n for (u, _), n in paid.items() if u == GATE[arm]) == survived
        assert paid[1940, 2035] == 1 and paid[417, 160] == survived
        for j, counter in enumerate(COUNTER):
            assert incoming(science, r, counter) == ([160] if survived and j == port else [])
        if survived:
            # The old observer 167 closed 160 after capture. The new terminal
            # forwards its one surplus. Remove those final entries in both books.
            previous = dict(guide["books"][f"{sector}/{sense}/open"])
            assert previous.pop("167") == "02" and previous["160"] == "0403"
            previous["160"] = "04"
            witnessed = dict(science)
            value = COUNTER[port]
            assert witnessed.pop(str(value))
            assert witnessed["160"] == "04" + bytes([r["160"].index(value)]).hex()
            witnessed["160"] = "04"
            assert previous == witnessed
            assert row == cases[f"{sector}/{sense}/3/{port}"]
        outcomes[sector, sense, mask, port] = (
            int(bool(incoming(science, r, COUNTER[0]))),
            int(bool(incoming(science, r, COUNTER[1]))), 1 - survived)
        assert sum(outcomes[sector, sense, mask, port]) == 1
    assert len(outcomes) == 32 and len(cases) == 40
    return outcomes


def rates(rows, mask, dark_fraction):
    result = [F(0)] * 3
    for sector, sense, port in product(SECTORS, (-1, 1), (0, 1)):
        weight = (dark_fraction if port else 1 - dark_fraction) / 4
        for j, n in enumerate(rows[sector, sense, mask, port]):
            result[j] += weight*n
    return tuple(result)


def main():
    rows = check_rows()
    ideal = {3: (1, 0, 0), 1: (F(1, 4), F(1, 4), F(1, 2)),
             2: (F(1, 4), F(1, 4), F(1, 2))}
    for t in (F(0), F(1, 6), F(1, 2), F(1)):
        result = {m: rates(rows, m, t) for m in (0, 1, 2, 3)}
        assert result[0] == (0, 0, 1) and result[3] == (1-t, t, 0)
        assert result[1] == result[2] == ((1-t)/2, t/2, F(1, 2))
        assert result[1][1] + result[2][1] == result[3][1]
        if t == F(1, 6):
            err = max(abs(x-y) for m in ideal for x, y in zip(result[m], ideal[m]))
            assert err == F(1, 6)
        if t == F(1, 2):
            # A balanced coherent input (A+iB)/sqrt(2) has exactly these same
            # rates on a Hadamard combiner. An independent phase reversal
            # by -i gives the aligned ideal on the all-open trial.
            for m in (1, 2, 3):
                a, b = int(bool(m & 1)), int(bool(m & 2))
                assert result[m][:2] == (F(a*a+b*b, 4),) * 2
                assert ideal[m][:2] == (F((a+b)**2, 4), F((a-b)**2, 4))
    # A setting-dependent receiver preloads a false inference. Match it fairly at D as a control.
    fake = rates(rows, 1, F(1))[1] - rates(rows, 3, F(0))[1]
    honest = rates(rows, 1, F(1))[1] - rates(rows, 3, F(1))[1]
    assert (fake, honest) == (F(1, 2), -F(1, 2))
    assert (ideal[1][1] + ideal[2][1] - ideal[3][1])/3 == F(1, 6)
    print("32 funded trials and eight paid blanks. Every surviving closed-arm book matches the clear one.")
    print("The two dark rates with one opaque arm sum to the clear dark rate.")
    print("Sharp worst discrepancy from the ideal coherent three-setting test: 1/6 per emission.")
    print("A shutter-correlated receiver choice fakes an excess of 1/2; the matched control removes it.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
