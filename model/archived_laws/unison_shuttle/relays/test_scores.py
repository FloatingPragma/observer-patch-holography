"""Scalar checks of the relay tests on the archived 818010 response tables."""

from collections import defaultdict
from math import cos, cosh, exp, fsum, log, sin

import pytest

from . import read, ring, score, turn


def rows(data, *keys):
    return zip(*(data[key].tolist() for key in keys), strict=True)


def verify(panel, observations, *, exact, next_write, loops=False):
    """One sign per source. A missing next reading reserves cash once per write."""
    by_write = defaultdict(lambda: defaultdict(list))
    terminal = set()
    missing = count = 0
    for t, src, values in observations:
        if values is None:
            terminal.add(t)
            missing += 1
        else:
            by_write[t][src].append(values)
            count += 1
    assert not terminal.intersection(by_write)
    assert panel["sources"] == sum(map(len, by_write.values()))
    if not loops:
        assert (panel["count"], panel["missing"]) == (count, missing)
    products = []
    channels = 2 if loops and next_write else 1
    for k in range(channels):
        grouped = {
            t: [fsum(row[k] for row in hits) for hits in sources.values()]
            for t, sources in by_write.items()
        }
        all_values = [x for write in grouped.values() for x in write]
        total = fsum(all_values)
        squares = fsum(x * x for x in all_values)
        if loops:
            assert panel["contrasts"][k] == pytest.approx(
                [total, squares], rel=1e-11, abs=1e-10
            )
        else:
            assert panel["sum"] == pytest.approx(total, rel=1e-11, abs=1e-10)
            assert panel["squares"] == pytest.approx(squares, rel=1e-11, abs=1e-10)
            if count:
                assert panel["mean"] == pytest.approx(total / count, abs=1e-11)
            else:
                assert panel["mean"] is None

        for j in range(13 if loops else 11):
            for direction in (-1, 1):
                rate = direction / 2**j
                logs = dict.fromkeys(terminal, log(1 / 16))
                for t, values in grouped.items():
                    u = (rate * x for x in values)
                    if exact:
                        value = fsum(z - log(cosh(z)) for z in u)
                    else:
                        value = fsum(z - z * z / 2 for z in u)
                    if next_write:
                        peak = max(value, 0)
                        value = peak + log((exp(-peak) + 15 * exp(value - peak)) / 16)
                    logs[t] = value
                products.append(fsum(logs.values()))
                if loops:
                    products.append(fsum(v for t, v in logs.items() if t <= 64))
    peak = max(products)
    expected = peak + log(fsum(exp(v - peak) for v in products) / len(products))
    assert panel["log_e"] == pytest.approx(expected, rel=1e-11, abs=1e-10)


def test_edge_products():
    T, data = read.load("818010")
    actual = score.compare(T, data)
    groups = {name: [] for name in ("source", "other", "one", "two", "three")}
    for t, src, e, d, s, delta, f, y, z, c in rows(
        data, "t", "src", "e", "d", "s", "delta", "f", "Y", "Ynext", "close"
    ):
        outcomes = dict(
            gain=f,
            before=y,
            opening=z - y,
            opening_net=z - y - f,
            close=c - y,
            close_net=c - y - f,
            both=(c + z) / 2 - y,
            both_net=(c + z) / 2 - y - f,
        )
        for name in ["source" if src == e else "other", *("one", "two", "three")[:d]]:
            groups[name].append((t, src, s * delta, outcomes))
    assert actual.keys() == groups.keys()
    for name, hits in groups.items():
        assert actual[name].keys() == hits[0][3].keys()
        for key, panel in actual[name].items():
            future = key.startswith(("opening", "both"))
            values = (
                (t, src, None if future and t == T else (factor * out[key],))
                for t, src, factor, out in hits
            )
            verify(
                panel,
                values,
                exact=key.startswith(("close", "both")),
                next_write=future,
            )


def test_ring_products():
    T, data = ring.load("818010")
    trials = {"same": [], "absent": [], "specified": [], "reverse": []}
    for t, src, d, g, s, G, now, after, prior in rows(
        data, "t", "src", "d", "gamma", "s", "current", "now", "after", "prior"
    ):
        signed = g * s
        trials["same"].append((d, t, src, (signed * (2 * now[1] - 3 * now[3]) / 5,)))
        for key, a in (("absent", 0), ("specified", 1), ("reverse", -1)):
            if t == T:
                trials[key].append((d, t, src, None))
                continue
            H = G - signed / 2
            angle = H + a * signed / 2
            scores = [0.0, 0.0]
            for pos, multiplier, block in ((0, 2, 1 / 9), (2, -3, -1 / 6)):
                z = complex(*after[pos : pos + 2])
                ref = complex(*now[pos : pos + 2]).conjugate()
                # Combine the two rotations before projecting the imaginary part.
                for k, value in enumerate((z, z * ref)):
                    theta = (angle + k * prior) * block
                    imag = value.imag * cos(theta) - value.real * sin(theta)
                    scores[k] += signed * multiplier * imag / 5
            trials[key].append((d, t, src, scores))
    for minimum in range(4):
        actual = turn.compare(T, data, minimum)
        assert actual["count"] == sum(d >= minimum for d in data["d"].tolist())
        assert actual["missing"] == sum(
            d >= minimum and t == T for d, t in rows(data, "d", "t")
        )
        for key, observations in trials.items():
            selected = (
                (t, src, value) for d, t, src, value in observations if d >= minimum
            )
            verify(
                actual[key], selected, exact=True, next_write=key != "same", loops=True
            )


def test_empty_and_terminal_only():
    T, edges = read.load("818010")
    _, loops = ring.load("818010")
    for empty in (False, True):

        def select(data):
            mask = data["t"] == (T + 1 if empty else T)
            return {k: v[mask] for k, v in data.items()}

        edge = score.compare(T, select(edges))["source"]
        loop = turn.compare(T, select(loops), 0)
        assert bool(edge["opening"]["missing"]) == bool(loop["missing"]) == (not empty)
        for key in ("opening", "opening_net", "both", "both_net"):
            assert edge[key]["log_e"] == pytest.approx(0 if empty else log(1 / 16))
        # Only the long horizon sees the terminal write at 514.
        for key in ("absent", "specified", "reverse"):
            assert loop[key]["log_e"] == pytest.approx(0 if empty else log(17 / 32))
        if empty:
            assert edge["close"]["log_e"] == pytest.approx(0)
            assert loop["same"]["log_e"] == pytest.approx(0)
