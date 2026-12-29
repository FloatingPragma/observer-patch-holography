"""Calibrate one signed current across two joined optical receivers.

The eight exterior receivers include B on two contacts. The meter uses four
adjustable outlet gains, requires equal gain on M's two outlets, and assigns
zero to B and W's two outlets. Fit only the four named entrance standards.
"""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLUX = run_path(str(HERE / "outlet_charge_read.py"))
J, load, peers = (FLUX[k] for k in ("J", "load", "peers"))
C, T, M, Z = J["COLD"]["STAR"]
N, _, D, W = J["STAR"]
B, P = J["B"], J["P"]
CORE = (C, T, M, Z, N, D, W)
A, X, E, V = 32676979, 32676889, 32674313, 32676977
GROUPS = ((A,), (P,), (X,), (E, V))
OUTSIDE = {v for u in CORE for v in peers(u) if v not in CORE}
REFERENCE = {T: 1, Z: 1, C: 0, N: 0}


def solve(matrix, rhs):
    """Require four independent calibration rows; solve the exact 4×4 system."""
    aug = [
        [*map(Fraction, row), Fraction(b)] for row, b in zip(matrix, rhs, strict=True)
    ]
    det = Fraction(1)
    for i in range(4):
        j = next((k for k in range(i, 4) if aug[k][i]), None)
        assert j is not None, "Calibration does not separate the four gains"
        if j != i:
            aug[i], aug[j] = aug[j], aug[i]
            det = -det
        pivot = aug[i][i]
        det *= pivot
        aug[i] = [x / pivot for x in aug[i]]
        for k in range(4):
            if k != i:
                a = aug[k][i]
                aug[k] = [x - a * y for x, y in zip(aug[k], aug[i], strict=True)]
    return [row[-1] for row in aug], det


def source_of(v, word):
    origins = [
        u for u in CORE if v in peers(u) and J["COLD"]["from_payer"](u, v) == word
    ]
    assert len(origins) == 1
    return origins[0]


def batch(row, dose):
    """Pair each issue with its actual recipient, including the shared B outlet."""
    assert set(row) == {"opening", "final", "exits", "internal"}
    before, after = (FLUX["priced"](row[k], CORE) for k in ("opening", "final"))
    assert set(map(int, row["exits"])) == OUTSIDE
    assert set(map(int, row["internal"])) == set(CORE)
    sent, got = Counter(), Counter()
    for u, (holding, door) in before.items():
        assert holding == 1
        holding += dose.count(u)
        for t in bytes.fromhex(row["internal"][str(u)]):
            if t < 3:
                assert t == door and holding >= 2
                sent[u, peers(u)[door]] += 1
                door = (door + 1) % 3
                holding -= 1
            else:
                got[source_of(u, t), u] += 1
                holding += 1
        assert after[u] == (holding, door) and holding == 1
    counts = {}
    for v in OUTSIDE:
        word = bytes.fromhex(row["exits"][str(v)])
        for t in word:
            got[source_of(v, t), v] += 1
        counts[v] = len(word)
    assert sent == got and sum(counts.values()) == len(dose)
    return counts, sent


def value(u, state, weights):
    stock, door = state
    return weights[u] * stock + sum(weights[u] - weights[v] for v in peers(u)[:door])


def verify(data):
    assert set(data) == {"settings"}
    rows = data["settings"]
    assert len(OUTSIDE) == 8 and sum(v in OUTSIDE for u in CORE for v in peers(u)) == 9
    assert {u for u in CORE if B in peers(u)} == {T, D}
    assert OUTSIDE == {A, P, X, E, V, B, *(v for v in peers(W) if v != N)}
    cases = ("blank", "flight", "last")
    menu = {str(u): [u] * 105 for u in CORE}
    for letter, hub in (("C", C), ("N", N)):
        menu[letter + "3"] = [hub] * 3
        menu[letter + "three"] = list(peers(hub))
    assert set(rows) == {f"{c}/{k}" for c in cases for k in menu}
    weights = None
    for c in cases:

        def shot(k):
            return rows[f"{c}/{k}"]

        results = {}
        for k, dose in menu.items():
            row = shot(k)
            assert row["opening"] == shot(str(T))["opening"]
            results[k] = batch(row, dose)
            if k.isnumeric():
                assert row["opening"] == row["final"]
        # Only these four rows enter the fit. Subsequent cases repeat its calibration.
        matrix = [
            [sum(results[str(u)][0][v] for v in group) for group in GROUPS]
            for u in REFERENCE
        ]
        gains, det = solve(matrix, [105 * h for h in REFERENCE.values()])
        assert det and gains == [3, 3, -3, -3]
        boundary = dict.fromkeys(OUTSIDE, 0)
        for group, gain in zip(GROUPS, gains, strict=True):
            boundary.update(dict.fromkeys(group, gain))
        measured = {
            u: sum(boundary[v] * n for v, n in results[str(u)][0].items()) / 105
            for u in CORE
        }
        assert measured == {C: 0, N: 0, T: 1, Z: 1, D: -1, M: -2, W: 0}
        calibrated = measured | boundary
        assert all(
            3 * calibrated[u] == sum(calibrated[v] for v in peers(u)) for u in CORE
        )
        for u in CORE:
            for k, v in enumerate(peers(u)):
                assert (
                    value(u, (2, k), calibrated)
                    == value(u, (1, (k + 1) % 3), calibrated) + calibrated[v]
                )
        if weights is not None:
            assert calibrated == weights
        weights = calibrated
        for k, dose in menu.items():
            row = shot(k)
            cold, paid = (FLUX["priced"](row[p], CORE) for p in ("opening", "final"))
            stored = sum(
                value(u, paid[u], weights) - value(u, cold[u], weights) for u in CORE
            )
            out = sum(weights[v] * n for v, n in results[k][0].items())
            assert stored + out == sum(weights[u] for u in dose)
        for letter, hub in (("C", C), ("N", N)):
            a, b = letter + "3", letter + "three"
            assert all(shot(a)[k] == shot(b)[k] for k in ("final", "exits"))
            assert results[a][1] == results[b][1] + Counter(
                {(hub, v): 1 for v in peers(hub)}
            )
    return weights


def optical(data, weights):
    """Reconstruct the independently calibrated seven-site current on the optical cuts."""
    original = load(HERE.parent / "recoil_spectrum/books.json.gz")
    read_route = J["COLD"]["BASE"]["BASE"]["decode_prefix"]
    cases = ("flight", "last", "blank", "miss", "capture", "bypass")
    assert set(data["trials"]) == {f"{t}/{c}" for t in (-1, 1) for c in cases}
    # A conditional, one-site extension can also price B's recorded compensation.
    other = 32676874
    assert peers(B) == (T, D, other) and other not in weights
    extended = weights | {other: 0}
    assert [value(B, (0, k), extended) for k in range(3)] == [0, -1, 0]
    assert peers(Z) == (N, C, P)
    assert [value(Z, (0, k), weights) for k in range(3)] == [0, 1, 2]
    for key, row in data["trials"].items():
        turn, case = key.split("/")
        start, routes = J["routes"](int(turn), case, original)
        assert row["start"] == start and row["books"] == row["prefixes"]["final"]
        assert row["prices"].keys() == row["prefixes"].keys() == routes.keys()
        opening = J["price_panel"](row["prices"]["base"])
        base = {u: value(u, opening[u], weights) for u in CORE}
        for cut, path in routes.items():
            assert read_route(row["prefixes"][cut], start) == path
            predicted = base.copy()
            assert not path or path[0] not in CORE
            entering, leaving = Counter(), Counter()
            for u, v in zip(path, path[1:]):
                if u in CORE:
                    predicted[u] -= weights[v]
                    if v not in CORE:
                        leaving[u, v] += 1
                if v in CORE:
                    predicted[v] += weights[v]
                    if u not in CORE:
                        entering[u, v] += 1
            # The registered B→T and B→D entries have opposite signed gains.
            assert entering == Counter({(B, u): 1 for u in (T, D) if u in path})
            assert leaving == (
                Counter({(T, B): 1}) if T in path and path[-1] != T else Counter()
            )
            state = J["price_panel"](row["prices"][cut])
            actual = {u: value(u, state[u], weights) for u in CORE}
            assert actual == predicted
            diff = {u: n - base[u] for u, n in actual.items() if n != base[u]}
            assert diff == {u: weights[u] for u in (T, D) if u in path}
            flux = sum(weights[v] * n for (_, v), n in entering.items()) - sum(
                weights[v] * n for (_, v), n in leaving.items()
            )
            assert sum(diff.values()) == flux
            # This extension uses one added exterior zero. B's price/door is measured.
            delta_b = value(B, state[B], extended) - value(B, opening[B], extended)
            assert delta_b == -flux
            if T in path or D in path:
                if D in path:
                    assert (state[D][0], state[N][0]) == (
                        1 + int(case != "capture") - int(N in path),
                        int(N in path),
                    )
                if T in path:
                    assert state[T][0] == 1 + int(path[-1] == T)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    h = verify(load(HERE / "joined.json.gz"))
    optical(load(HERE / "paired_star.json.gz"), h)
    print(
        "Four calibration shots fix gains (3,3,−3,−3); 105-grant held batches give D −1, M −2, W 0."
    )
    print(
        "T retains +1 and D retains −1, including after the work reaches N. B's measured hand accounts for the intermediate balance on the stated extension."
    )
