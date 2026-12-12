"""Do all exterior readers miss the stored field work?"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, zeros

from .....row_26.catalogue_source import measure as catalogue
from .....row_26.catalogue_source.stress.total.retained.ledger.pump import read as pump

HERE = Path(__file__).resolve().parent
PARENT = pump.HERE / "readings.json"
CUT = pump.ledger.HERE / "readings.json"
PAIR = catalogue.HERE / "readings.json"


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def inventory():
    data = catalogue.source_data()
    summary, checks = catalogue.inventory(data)
    old = json.loads(PAIR.read_bytes())
    assert summary == old["summary"]
    counts = Counter()
    for local, entry in zip(data[1], checks, strict=True):
        # Enumerate the commutators against every seam and every other face.
        u = entry["u"] + [0] * (len(local["ids"]) - 2)
        d = []
        adj = [0] * len(u)
        for a, b in zip(local["left"], local["right"], strict=True):
            assert a >= 0
            value = u[a] - (u[b] if b >= 0 else 0)
            d.append(value)
            if value:
                assert b >= 0
                adj[a] += value
                adj[b] -= value
        norm = entry["N"]
        lam = entry["lam"]
        assert sum(x * x for x in d) == lam * norm
        assert all(6 * adj[i] == lam * k * u[i] for i, k in enumerate(local["corners"]))
        assert adj[2:] == [0] * (len(adj) - 2)
        counts[str(lam)] += 1
    return dict(
        pairs=summary["pairs"],
        by_eigenvalue=dict(sorted(counts.items())),
        independent=summary["rank"],
        active=summary["nonzero"],
        active_rank=summary["active_rank"],
    )


def outside_control(chart, C, owners, basis):
    # Three stock-restoring interior circuits, after the no-storage control.
    u = 4 * basis[:, 0] - 2 * basis[:, 1] + 66 * basis[:, 2]
    assert all(
        not value or {t[0], t[3]} <= owners
        for value, t in zip(u, chart["taps"], strict=True)
    )
    assert all(
        not value or a >= 0 and b >= 0
        for value, a, b in zip(u, chart["left"], chart["right"], strict=True)
    )
    assert u.dot(u) == 36 * 722
    assert C[:, 2].dot(u) == -274
    e, f = pump.step(chart, list(map(Q, u)), [Q()] * C.cols)
    assert f[2] == Q(274, 3)
    samples = []
    for i in (29, 33):
        a, b = chart["taps"][i][0], chart["taps"][i][3]
        assert not {a, b} & owners and not u[i]
        assert e[i] == Q(274, 171)
        samples.append(dict(edge=[a, b], first=str(e[i])))
    return dict(circuit_multipliers=[4, -2, 66], inside_cost=722, first_outside=samples)


def ask(chart, C, mask, basis, d, u, tickets):
    # An active, reversible drive strictly outside, on face 77347.
    pulse = 38 * C[:, 8]
    assert pulse == 38 * basis[:, 4]
    assert all(
        not value or (not mask[i] and chart["right"][i] >= 0)
        for i, value in enumerate(pulse)
    )
    responses = []
    for sign in (-1, 1):
        raw = list(map(Q, sign * pulse))
        e, f = pump.step(chart, raw, [Q()] * C.cols)
        assert e[29] == sign * Q(152, 171)
        for t in tickets:
            x, y = map(Q, t["initial"])
            a, b = pump.step(
                chart, list(map(Q, sign * pulse + x * d)), list(map(Q, y * u))
            )
            assert Matrix(a) - Matrix(e) == d * ((x + y) / 3)
            assert Matrix(b) - Matrix(f) == u * (y - 2 * x)
        responses.append(
            dict(
                repetitions=sign * 38,
                off=str(e[29]),
                on=str(a[29]),
                on_minus_off=str(a[29] - e[29]),
            )
        )
    return dict(
        face=chart["ids"][8],
        edge=[chart["taps"][29][j] for j in (0, 3)],
        readings=responses,
    )


def record(full=False):
    previous = pump.run(full)
    assert previous == json.loads(PARENT.read_bytes())
    assert previous["manifest_sha256"] == catalogue.PIN
    cut = json.loads(CUT.read_bytes())["cut"]
    assert digest(CUT) == previous["ledger_sha256"]
    owners = set(cut["owners"])
    chart, C, A = pump.chart()
    mask = Matrix([int({t[0], t[3]} <= owners) for t in chart["taps"]])
    basis, words = pump.circuits(chart, C, owners)
    assert words == previous["circuits"]
    base, d = pump.drives(C, A)
    u = zeros(C.cols, 1)
    u[0], u[1] = 1, -1
    assert C * u == d and C.T * d == 6 * A * u and A * u == u
    assert d.dot(d) == 12 and u.dot(u) == 2
    # [E,Y]/i and [X,Phi]/i in units where [E,Phi]/i = 18 C.
    electric = 9 * d
    flux = 18 * C.T * d / 12
    assert d.dot(electric) / 12 == flux.dot(u) / 2 == 9
    support = [i for i, e in enumerate(electric) if e]
    assert len(support) == 12 and all(mask[i] for i in support)
    assert [i for i, f in enumerate(flux) if f] == [0, 1]
    assert 0 in support and d[0] == 1 and C[0, 2] == -1
    assert sum(C[0, j] ** 2 / A[j, j] for j in range(C.cols)) == Q(20, 19)
    off = pump.trace(chart, C, A, mask, basis, base, d, 0, 0)
    control = next(
        row
        for row in previous["controls"]
        if row["exterior_sign"] == 1 and row["m"] == row["n"] == 0
    )
    assert all(control[k] == v for k, v in off["history"][-1].items())
    assert [
        off["history"][-1][key]
        for key in ("inside_to_field", "outside_to_field", "field")
    ] == ["-722", "722", "0"]
    outside = [i for i, row in enumerate(words) if not row["inside"]]
    tickets = []
    for m, n, weight in pump.MIX:
        for sign in (-1, 1):
            active = pump.trace(chart, C, A, mask, basis, base, d, sign * m, sign * n)
            assert active["current"] == off["current"]
            for a, b in zip(active["history"], off["history"], strict=True):
                assert a["outside_to_field"] == b["outside_to_field"]
                assert all(a["repetitions"][i] == b["repetitions"][i] for i in outside)
            assert a["field"] == "722" and a["inside_to_field"] == "0"
            x = sign * (Q(m, 3) + n)
            y = -2 * sign * m
            assert ((y - x) ** 2 + 5 * x * x) / 18 == 722
            e, f = pump.step(chart, list(map(Q, d * x)), list(map(Q, u * y)))
            assert Matrix(e) == d * ((x + y) / 3) and Matrix(f) == u * (y - 2 * x)
            tickets.append(
                dict(
                    m=sign * m,
                    n=sign * n,
                    weight=str(weight / 2),
                    initial=[str(x), str(y)],
                    first_inside=str(e[0]),
                )
            )
    threshold = 14
    assert min(abs(Q(t["first_inside"])) for t in tickets) == Q(266, 9) > 2 * threshold
    assert Q(81 * 20, 19) / (1 - Q(12, 36)) < 12**2
    return dict(
        release=previous["release"],
        run=previous["run"],
        manifest_sha256=catalogue.PIN,
        source_sha256=digest(PARENT),
        cut_sha256=digest(CUT),
        inventory_sha256=digest(PAIR),
        catalogue=inventory(),
        owners=sorted(owners),
        bridge=cut["outward_bridge"],
        supported_seams=[
            [chart["taps"][i][0], chart["taps"][i][3], int(d[i])] for i in support
        ],
        supported_fluxes=chart["ids"][:2],
        shared_face=chart["ids"][2],
        common_outside_ledger=[item["outside_to_field"] for item in off["history"]],
        common_inward=[v["inward"] for v in off["current"]],
        off=dict(inside=-722, stored=0),
        on=dict(inside=0, stored=722),
        ticket_displacements=tickets,
        inside=dict(
            edge=[chart["taps"][0][0], chart["taps"][0][3]],
            threshold=threshold,
            variance_below=12,
            conditional_error_below="1/1000",
        ),
        asked=ask(chart, C, mask, basis, d, u, tickets),
        outside_control=outside_control(chart, C, owners, basis),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    print(json.dumps(record(parser.parse_args().full), indent=2, allow_nan=False))
