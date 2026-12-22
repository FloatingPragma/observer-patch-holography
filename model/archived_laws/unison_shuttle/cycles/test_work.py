"""Recheck slots, currents, prices and conditional precision on the quiet deliveries."""

import json

import numpy as np
from scipy.linalg import solve_sylvester

from ...unison_loom import balance
from .. import records
from . import paths, prices, work


def check_tracks(info, lab):
    """Walk one label at a time using only that label's next local appointment."""
    primary, mesh, flux = paths.follow(info, lab)
    homes, T = mesh.n, info["passes"]
    code = records.sphere._codes(info).reshape(homes, T, 3).astype(int)
    other = lab.transpose(1, 0, 2)
    old, peer, new = code // 27, code // 9 % 3, code // 3 % 3
    D = balance.design(info)[0]
    edge = np.full((homes, homes), -1, int)
    a, b = D.argmax(0), D.argmin(0)
    edge[a, b] = edge[b, a] = np.arange(len(a))
    # Use the higher endpoint alone for the signed current.
    h, time, slot = np.nonzero(other < np.arange(homes)[:, None, None])
    idx = h, time, slot
    signed = np.full_like(flux, 9)
    signed[time, edge[h, other[idx]]] = old[idx] - new[idx]
    np.testing.assert_array_equal(signed, flux)
    initial = np.asarray(info["initial_loads"])
    np.testing.assert_array_equal(
        np.cumsum(signed, axis=0) @ D.T, new[:, :, -1].T - initial
    )

    starts = [(h, 0, q - 1) for h, q in enumerate(initial) if q != 1]
    for h, t, s in zip(*np.where((old == peer) & (old != 1))):
        starts.append((h, 3 * t + s + 1, old[h, t, s] - 1))
    tracks = []
    for home, k, sign in starts:
        events = []
        while k < 3 * T:
            t, slot = divmod(k, 3)
            pos = home, t, slot
            assert old[pos] - 1 == sign
            if peer[pos] != 1:
                break
            j = other[pos]
            dest = home if new[pos] != 1 else j
            events.append((t + 1, edge[home, j], home, j, dest))
            if dest != home:
                k = 3 * t + np.flatnonzero(other[dest, t] == home).item()
            k += 1
            home = dest
        tracks.append((sign, events))
    assert sorted(tracks) == sorted((p["sign"], p["events"]) for p in primary)
    return mesh, signed, D


def check_prices(info, tape, result):
    mesh, f, D = check_tracks(info, tape["lab"])
    C = balance.loops(info, D)
    B = 2 * C / abs(C).sum(0)
    np.testing.assert_allclose(prices.kick_matrix(mesh).toarray(), B)
    # Use a grounded charge solve, independent of the ring eigensystem.
    d = D[:-1]
    q = np.cumsum(f @ d.T, axis=0)
    field = np.linalg.solve(d @ d.T, q.T).T @ d
    gradient = field.copy()
    gradient[1:] += field[:-1]
    opening = (tape["lo"] + tape["hi"]) / 2
    opening[0] = 0
    closing = np.vstack((opening[1:], tape["close"][-1]))
    rates = tape["rate"] @ np.array([0.0, 0.4, 0.0, -0.6])
    kick = rates @ B.T
    _, _, trips = paths.masks(info, tape["lab"])
    for panel in ("hold", "whole", "reverse", "all"):
        row = result[panel]
        F = f if panel == "all" else paths.selected(f, mesh, trips[panel])
        first = np.sum(F * (opening + F / 2)) / 6
        mid = np.sum(F * (opening + closing)) / 12
        np.testing.assert_allclose(
            [
                row["first"]["electric"]["value"],
                row["mid"]["electric"]["value"],
                row["gap"]["loop"]["value"],
                row["gauss"],
            ],
            [first, mid, np.sum(kick * F) / 12, np.sum(gradient * F) / 12],
            atol=1.0e-8,
        )
        if panel == "reverse":
            # A loop-only reconstruction of E can have an arbitrary initial
            # value on each seam as these returns use zero net flux per seam.
            end = np.cumsum(f - kick, axis=0)
            start = end - (f - kick)
            np.testing.assert_allclose(
                [row["first"]["loop"]["value"], row["mid"]["loop"]["value"]],
                [np.sum(F * (2 * start + F)) / 12, np.sum(F * (start + end)) / 12],
                atol=1.0e-8,
            )


def compare(x, y):
    if isinstance(x, dict):
        assert set(x) == set(y)
        for k in x:
            compare(x[k], y[k])
    elif isinstance(x, float):
        np.testing.assert_allclose(x, y, atol=1.0e-8, rtol=1.0e-9)
    else:
        assert x == y


def test_receipts():
    data = json.loads((work.HERE / "work.json").read_text())
    assert data["manifest"] == records.booking.digest(records.ROOT / "manifest.json")
    pins = json.loads((records.ROOT / "manifest.json").read_text())["cases"]
    seals = json.loads((records.ROOT / "receipts.json").read_text())
    quiet = {k: v for k, v in pins.items() if k.endswith("/quiet")}
    assert len(quiet) == 16 and set(quiet) == set(data["cases"])
    for key, pin in quiet.items():
        info, tape, _, seal = records.receive(records.ROOT, key, pin)
        assert seal == seals[key]
        row = data["cases"][key]
        check_prices(info, tape, row)
        # Instrument control only. Once paths are recorded, no price may
        # use a close capable of influencing selection.
        tape["close"][:-1] = np.nan
        compare(work.score(info, tape), row)
    for policy, pooled in data["pooled"].items():
        compare(
            work.totals(
                [r for k, r in data["cases"].items() if k.startswith(policy + "/")]
            ),
            pooled,
        )


def test_calibration():
    key = "shuttle/L2-114093/quiet"
    pin = json.loads((records.ROOT / "manifest.json").read_text())["cases"][key]
    info, tape, _, _ = records.receive(records.ROOT, key, pin)
    mesh, f, trips = paths.masks(info, tape["lab"])
    F = paths.selected(f, mesh, trips["hold"])
    w = F / 12
    w[:-1] += F[1:] / 12
    A = np.eye(len(f)) - np.eye(len(f), k=-1)
    B = prices.kick_matrix(mesh)
    # Full Sylvester equation compared with the reduced tridiagonal solve.
    expected = solve_sylvester(A @ A.T, (13 / 25) * (B @ B.T).toarray(), A @ w)
    np.testing.assert_allclose(prices.calibrate(B, w), expected, atol=1.0e-8)
