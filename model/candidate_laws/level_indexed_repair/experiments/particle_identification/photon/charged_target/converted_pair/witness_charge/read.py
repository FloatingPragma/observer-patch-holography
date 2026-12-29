"""Count unwrapped receiver responses for the actual optical catch and its controls."""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "b_probe_read.py"))
T, B, D, X, R, N = (PRIOR[k] for k in ("T", "B", "D", "X", "R", "N"))
ORDER = (T, B, D, X, R, N)
load = PRIOR["load"]


def cum(report, slots, hit, close):
    """R arrivals through the named pilot closure, including all setup hits."""
    n = report["gate"] - report["before"] - 1
    assert n >= 0
    for w in bytes.fromhex(report["word"]):
        if slots == 0:
            return n
        if w == hit:
            n += 1
        else:
            assert w == close
            slots -= 1
    assert slots == 0
    return n


def read(report, blank, data):
    o, k = data["receiver"], data["pilot"]
    hit, close = (PRIOR["OPEN"]["SLOT"](u, o) for u in (R, k))
    response = []
    for label in ("line", "branch"):
        spec = data["probes"][label]
        ref, obs = blank[label], report[label]
        base = PRIOR["pattern"](ref, o, k, spec)
        test = PRIOR["pattern"](obs, o, k, spec)
        s = PRIOR["shift"](base, test)
        warm = spec["warm"]
        correction = cum(obs, warm, hit, close) - cum(ref, warm + s, hit, close)
        response.append((s, correction, s + F(len(base), sum(base)) * correction))
    return response


def real_gains(data):
    # The harmonic mean at every worker includes the actual register O as the
    # sole unit exterior counter. Normalize one grant at T to one in each mounting.
    o = data["receiver"]
    columns = ([1, 3, 8, 21, 55, 0], [1, 3, 8, F(55, 3), 47, F(8, 3)])
    for (label, spec), g in zip(
        ((k, data["probes"][k]) for k in ("line", "branch")), columns, strict=True
    ):
        h = dict(zip(ORDER, g, strict=True))
        h[o] = F(spec["period"], 1 if label == "line" else 3)
        for u in spec["workers"]:
            assert 3 * h[u] == sum(h.get(v, 0) for v in PRIOR["peers"](u))
    return dict(zip(ORDER, zip(*columns, strict=True), strict=True))


def spent(counts, gain):
    return tuple(sum(gain[u][j] for u in counts) for j in (0, 1))


def whole_optics(data, raw):
    gain = real_gains(data)
    for label, ref in data["references"].items():
        zero = ref["tests"]["empty"]
        incoming = raw[label]
        for key, report in (ref["tests"] | incoming["tests"]).items():
            doses = (data["doses"] | {"3R": [R] * 3, "X+46N": [X] + [N] * 46})[key]
            observed = read(report, zero, data)
            assert tuple(y[2] for y in observed) == spent(doses, gain)
        x = ref["tests"]["X"]
        for candidate, extras in (("3R", (1, 1)), ("X+46N", (0, 1))):
            for mount, extra in zip(("line", "branch"), extras, strict=True):
                y = incoming["tests"][candidate][mount]
                assert y["before"] == x[mount]["before"] == 0
                assert y["gate"] == x[mount]["gate"] + extra
                assert y["word"] == x[mount]["word"]
        actual = defaultdict(bytearray)
        outs = []
        for u, v, issue, receipt in incoming["turn"]:
            assert u == R and PRIOR["peers"](R)[issue] == v
            assert receipt == PRIOR["OPEN"]["SLOT"](u, v)
            actual[str(u)].append(issue)
            actual[str(v)].append(receipt)
            outs.append(v)
        assert len(outs) == 3 and set(outs) == set(PRIOR["peers"](R)) == {
            X,
            32676871,
            data["receiver"],
        }
        assert {k: v.hex() for k, v in actual.items()} == incoming["books"]
    ops = {}
    for key, row in data["optical"].items():
        ref = data["references"][row["reference"]]["tests"]["empty"]
        values = read(row["tests"], ref, data)
        case = key.split("/")[1]
        expected = {
            "flight": gain[X],
            "last": gain[X],
            "blank": (0, 0),
            "divert": gain[N],
        }[case]
        assert tuple(y[2] for y in values) == expected
        ops.setdefault(case, set()).add(tuple(values))
    return ops


def uniqueness():
    # Below line score 23 any competitor has R=0, X<=1. Write the remaining
    # T, B, D line score as a nonnegative integer n (all values are attainable).
    target = (21, F(55, 3))
    least = [None, None]
    for x in range(2):
        for n in range(23 - 21 * x):
            for leaf in range(9):
                if (x, n, leaf) == (1, 0, 0):
                    continue
                vals = (21 * x + n, F(55, 3) * x + n + F(8, 3) * leaf)
                error = max(abs(q - t) for q, t in zip(vals, target, strict=True))
                least[0] = error if least[0] is None else min(least[0], error)
                if not x:
                    least[1] = error if least[1] is None else min(least[1], error)
    # Line>=23 has error>=2; leaf>=9 gives branch>=24 and error>5.
    assert least == [1, F(5, 3)]
    return least


def main():
    data = load(HERE.parent / "b_probe.json.gz")
    PRIOR["verify"](
        data
    )  # Recheck the optical credits, all hand states, and the unique recurring orbit.
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(raw) == set(data["references"])
    result = whole_optics(data, raw)
    wiring = run_path(str(HERE.parent / "inlet_sources_read.py"))["wirings"]()
    assert all(h[R] == 0 and h[D] == 1 and h[X] == 3 for h in wiring)
    assert result["flight"] == result["last"] == {((21, 0, F(21)), (141, -1, F(55, 3)))}
    assert result["divert"] == {((0, 0, F(0)), (248, -2, F(8, 3)))}
    print(
        "Eight optical catches give (21,55/3), four diversions (0,8/3), four dark (0,0)."
    )
    print(
        "Three R grants give (165,141); X + 46N gives (21,141). Both phase pairs imitate X."
    )
    print(
        "Smallest discrepancies for another input and for any input omitting X:",
        *uniqueness(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
