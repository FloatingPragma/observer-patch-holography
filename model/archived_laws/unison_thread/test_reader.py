"""Receiver 0 controls on the shortest booked history, with signs withheld."""

import numpy as np
import pytest

from . import reader, run


def test_archive_census_and_paths():
    info, tape, signs, _ = run.receive("L1-1481001")
    inputs = {k: tape[k] for k in ("lab", "lo", "hi")}
    rows = reader.forecasts(info, inputs)
    for raw, calibrated in zip(rows, reader.native(info, inputs), strict=True):
        assert raw == pytest.approx(calibrated, abs=1e-12)
    words = reader.sphere._codes(info).reshape(80, 6, 3).transpose(1, 0, 2)
    changed = (words // 27 != words // 3 % 3).any(2)
    np.testing.assert_array_equal(signs != 0, changed & (words[:, :, -1] // 3 % 3 == 1))
    endpoints = [(r["t"], r["j"]) for r in rows]
    assert endpoints == sorted(set(endpoints))
    assert all(signs[t - 1, j] != 0 for t, j in endpoints)
    by_origin = {r["origin"]: r for r in rows}
    assert len(by_origin) == len(rows) == 2 * info["strict_repairs"] == 22
    for row in rows:
        assert info["initial_loads"][row["origin"]] == 1 + row["q"] != 1
        if not row["moves"]:
            assert row["p"] == row["reset"] == row["dephase"]
    # 6 -> 20, then 20 -> 6 -> 9, then cancellation. Three swaps in two labels.
    assert (by_origin[6]["moves"], by_origin[6]["t"], by_origin[6]["j"]) == (2, 3, 9)
    assert not by_origin[6]["ambiguous"] and by_origin[47]["ambiguous"]

    mesh = reader.field.layout(info)
    edge = {tuple(ends): idx for idx, ends in enumerate(mesh.pair)}

    def turn(t, i, j):
        k = edge[min(i, j), max(i, j)]
        z = np.sqrt(1 / 3) * (tape["lo"][t - 1, k] - tape["hi"][t - 1, k]) / 2
        c = np.expm1(1j * z * (1 if i < j else -1))
        port = mesh.port[k]
        return (
            np.eye(5) + c * reader.ports.P[port] + c.conjugate() * reader.ports.Q[port]
        )

    def p(h):
        return abs(h[0] - 1j * h[3]) ** 2 / 2  # odd home

    # 46 cancels at slot 0 but crosses to 47 in slot 2. At write 1
    # the transport on a crossing equals the same local rotation.
    plus = reader.field.RESET
    start = turn(1, 46, 49) @ reader.STEP @ plus
    hop = turn(1, 46, 47)
    end = turn(1, 47, 44) @ hop @ hop @ turn(1, 46, 64) @ start
    r = by_origin[46]
    assert (r["t"], r["j"]) == (1, 47) and not signs[0, 46]
    assert r["p"] == pytest.approx(p(end), abs=1e-13)
    assert abs(p(end) - p(start)) > 1e-3

    # 35 moves to 33. Apply a relative sign flip at close one and
    # average the two detector predictions to implement dephasing.
    hop = turn(1, 35, 33)
    first = hop @ hop @ turn(1, 35, 34) @ reader.STEP @ plus
    second = turn(2, 33, 35) @ turn(2, 33, 74) @ turn(2, 33, 13) @ reader.STEP
    exact = p(second @ first)
    flipped = p(second @ (first * [1, 1, 1, -1, -1]))
    r = by_origin[35]
    assert (r["t"], r["j"], r["moves"]) == (2, 33, 1)
    assert (r["p"], r["reset"], r["dephase"]) == pytest.approx(
        (exact, p(second @ plus), (exact + flipped) / 2), abs=1e-13
    )
    assert abs(exact - flipped) > 0.1

    # Swap the recorded offers on a known odd contact.
    k = edge[33, 35]
    low, high = inputs["lo"].copy(), inputs["hi"].copy()
    low[0, k], high[0, k] = high[0, k], low[0, k]
    with pytest.raises(ValueError, match="offer order"):
        reader.forecasts(info, dict(inputs, lo=low, hi=high))
