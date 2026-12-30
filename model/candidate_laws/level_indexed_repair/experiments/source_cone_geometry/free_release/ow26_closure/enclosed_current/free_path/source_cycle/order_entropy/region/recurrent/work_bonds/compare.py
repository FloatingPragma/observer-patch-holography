"""Compare the frozen work-price forecast with paid observations on both apertures."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import exp, log, prod
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PRICES = HERE.parents[4] / "work_range"
F = run_path(str(HERE / "forecast.py"))
EDGES = F["EDGES"]


def point_tables(edges, distance):
    """Take minors of the dipole matrix of paired squared work ranges."""
    dim = len(edges)
    kernel = [
        [
            (distance(a, y) + distance(b, x) - distance(a, x) - distance(b, y)) / 2
            for x, y in edges
        ]
        for a, b in edges
    ]
    incl = []
    for mask in range(1 << dim):
        chosen = [i for i in range(dim) if mask & (1 << i)]
        minor = [[(kernel[i][j], kernel[i][j]) for j in chosen] for i in chosen]
        incl.append(F["determinant"](minor)[0])
    cells = [
        sum(
            (-1) ** (k ^ mask).bit_count() * value
            for k, value in enumerate(incl)
            if k & mask == mask
        )
        for mask in range(1 << dim)
    ]
    assert sum(cells) == 1
    return cells, incl


def small():
    read = run_path(str(HERE.parent / "read.py"))
    load = read["load"]
    key = "1477/0"
    panel = load(HERE.parents[3] / "books.json.gz")[key]
    moves, paths = read["transitions"](panel, load(HERE.parent / "books.json.gz")[key])
    recurrent, _ = read["partition"](panel, moves)
    actual = read["chronology"](
        panel, load(HERE.parent / "cycles.json.gz")[key], moves, paths, recurrent
    )
    sites = panel["sites"]
    edges = [(0, u) for u in sites[1:]]
    freq = Counter()
    for door_numbers in actual.values():
        last = {
            u: panel["doors"][str(u)][d]
            for u, d in zip(sites, door_numbers, strict=True)
        }
        freq[
            sum(
                1 << k for k, (u, v) in enumerate(edges) if last[u] == v or last[v] == u
            )
        ] += 1
    # G00=1/2, G0j=1/6, Gjj=7/18, Gij=1/18 for distinct leaves.
    # Check the inverse against every working door, including the grounded exits.
    green = {
        (u, v): (
            Q(1, 2)
            if u == v == 0
            else Q(1, 6)
            if 0 in (u, v)
            else Q(7, 18)
            if u == v
            else Q(1, 18)
        )
        for u in sites
        for v in sites
    }
    for u in sites:
        for v in sites:
            assert 3 * green[u, v] - sum(
                green.get((w, v), 0) for w in panel["doors"][str(u)]
            ) == int(u == v)
    cells, incl = point_tables(
        edges, lambda u, v: green[u, u] + green[v, v] - 2 * green[u, v]
    )
    assert all(54 * p == freq[i] for i, p in enumerate(cells))
    print("Four-station doors, exact 54-signature counts", [freq[i] for i in range(8)])
    print("Single, pair, triple inclusion probabilities", incl[1], incl[3], incl[7])


def purchased(forecast):
    read = run_path(str(PRICES / "read.py"))
    book = read["load"](PRICES / "bids.json.gz")["202/1477"]
    homes = {u for edge in EDGES for u in edge}
    for arm in ("blank", "0/96"):
        for budget in (24, 96):
            charges = {
                u: read["debit_totals"](
                    book, book["ruler"][arm][f"{u}/{budget}"], u, budget
                )
                for u in homes
            }

            def distance(u, v):
                a, b = charges[u], charges[v]
                return Q(a[u] + b[v] - a[v] - b[u], 3 * budget)

            cells, incl = point_tables(EDGES, distance)
            delta = max(abs(x - y) for x, y in zip(cells, forecast, strict=True))
            print(
                f"Paid {arm}, {budget} grants: maximum cell difference {float(delta):.6f}; "
                f"empty centre {float(cells[0] + cells[8]):+.7f}; "
                f"bond 1–2 {float(incl[1]):.6f}"
            )


def compare():
    document = json.loads((HERE / "forecast.json").read_text())
    assert document == json.loads(json.dumps(F["forecast"]()))
    patterns, inclusions = run_path(str(HERE / "observed.py"))["counts"]()
    n = sum(patterns)
    scale = document["scale"]
    for name, counts in (("patterns", patterns), ("inclusions", inclusions)):
        boxes = document[name]
        residual = max(
            max(abs(Q(k, n) - Q(endpoint, scale)) for endpoint in bounds)
            for k, bounds in zip(counts, boxes, strict=True)
        )
        assert residual < Q(1, 20)
        print(
            name,
            "maximum absolute difference including certification width",
            float(residual),
        )
    assert patterns[0] == patterns[8] == 0
    cells, incl = (
        [Q(lo + hi, 2 * scale) for lo, hi in document[name]]
        for name in ("patterns", "inclusions")
    )
    for mask in (1, 2, 4, 8, 3, 10, 12):
        print(
            f"Mask {mask:2}: predicted {float(incl[mask]):.7f}, measured {inclusions[mask]}/{n}"
        )
    for i, j in combinations((1, 2, 4, 8), 2):
        predicted = incl[i | j] / incl[i] - (incl[j] - incl[i | j]) / (1 - incl[i])
        measured = Q(inclusions[i | j], inclusions[i]) - Q(
            inclusions[j] - inclusions[i | j], n - inclusions[i]
        )
        print(
            f"Conditioning {j} on {i}, difference P(yes|yes) − P(yes|no): "
            f"{float(predicted):+.5f} forecast, {float(measured):+.5f} sample"
        )
    empty_independent = prod(1 - incl[i] for i in (1, 2, 4))
    print("Independent bonds predict", float(n * empty_independent), "empty centres.")
    print(
        "Probability of zero such observations in independent ideal trials:",
        exp(n * log(1 - float(empty_independent))),
    )
    for label, dist in (("forecast", cells), ("observed", [Q(k, n) for k in patterns])):
        print(
            label,
            "four-bond reading entropy (nats)",
            -sum(float(p) * log(p) for p in dist if p),
        )
    return cells


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and pass no arguments.")
    small()
    purchased(compare())
