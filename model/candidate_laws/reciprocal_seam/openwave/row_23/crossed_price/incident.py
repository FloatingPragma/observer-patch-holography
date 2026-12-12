"""Free incoming modes and the last charged transposition, on the entire path."""

from argparse import ArgumentParser
from itertools import product
import json

import numpy as np
from scipy.linalg import eigh

from ..pair_response import measure as native
from . import acquire as a

HERE = a.HERE
CHART = "c9d29a79b8f72e98c0471fe4d70459402e157861496299f0f155211a69ef701a"
BANDS = [(0.1, 0.5), (2.0, 3.0), (6.0, 8.5)]
AGES = [0, 9, 10, 28, 57]
N = 10**11


def chart():
    path = native.LDC / "science/pair_field"
    assert native.sha(path / "chart.py") == CHART
    reader = native.module(path, "chart")
    with np.load(a.sphere.CHART) as f:
        return reader.build_chart(
            dict(
                owners=len(f["neighbors"]),
                peers=f["neighbors"],
                back=f["reverse"],
                enrolled=(f["primary_rows"][:, 4:7] >> 4) != 3,
            )
        )


def ticks(values):
    return np.rint(N * np.asarray(values)).astype(np.int64).tolist()


def prepare(g, access):
    C, A = g.C, g.area
    M = C.multiply(1 / np.sqrt(A)).tocsr()
    w, V = eigh((M.T @ M).toarray())
    assert abs(w[0]) < 1e-10 and w[1] > 1e-9 and w[-1] < 9 + 1e-10
    columns = [np.zeros(g.S)]
    readings = []
    for lo, hi in BANDS:
        idx = np.where((w >= lo) & (w <= hi))[0]
        proj = (M[access] @ V[:, idx]).ravel() / np.sqrt(w[idx])
        j = int(idx[np.argmax(abs(proj))])
        e = M @ V[:, j] / np.sqrt(w[j])
        if e[access] < 0:
            e = -e
        curl = C.T @ e
        assert np.linalg.norm(g.G.T @ e) < 1e-10
        assert np.linalg.norm(M @ (M.T @ e) - w[j] * e) < 1e-10
        B = curl / (6 * A)
        next_e = e + C @ (B - curl / (3 * A)) / 3
        readings.append(
            dict(
                band=[lo, hi],
                member=j,
                lines=len(idx),
                meters=ticks([e @ e, curl @ (curl / A), e[access], next_e[access]]),
            )
        )
        columns.extend((e, -e))
    e = np.stack(columns, axis=1)
    return readings, e, (C.T @ e) / (6 * A[:, None])


def acquire(mounted):
    _, route = a.inspect(mounted)
    g = chart()
    seams = g.seams.tolist()
    bridge, leaf, access, r, s = [
        seams.index(edge)
        for edge in (
            [3665, 3676],
            [3670, 3676],
            [3665, 3667],
            [3664, 3667],
            [3666, 3667],
        )
    ]
    assert [g.C[i].nnz for i in (bridge, leaf, access)] == [0, 0, 2]
    readings, E0, B0 = prepare(g, access)
    tasks = list(product(range(7), AGES, a.DITHERS))
    picks = [x[0] for x in tasks]
    E = np.ascontiguousarray(E0[:, picks])
    B = np.ascontiguousarray(B0[:, picks])
    E[[leaf, bridge, access, r, s]] += np.array([1, -1, -2, 1, 1])[:, None]
    table, start, J = a.hardware()
    n = np.array([int(x[1] == 5) for x in table])
    # Reference word B or R. L differs only on the central bridge by +3.
    amp = np.tile(start, (2, len(tasks), 1)).astype(complex)
    masks = np.stack((np.ones(5), (-1j) ** n))[:, None, :]

    def move(signs):
        E[leaf] -= signs
        E[bridge] += signs
        E[access] -= signs

    for window in range(2):
        durations = np.array(
            [64 + (-1) ** window * u + xy[window] for _, u, xy in tasks]
        )
        move(1)
        for t in range(128):
            move(-(durations == t).astype(float))
            B -= (g.C.T @ E) / (3 * g.area[:, None])
            E += (g.C @ B) / 3
            amp *= np.exp(-1j * (E[bridge, :, None] + 3 * n) ** 2 / 108)
        assert np.all(E[bridge] == -1)
        amp = (amp * masks) @ J.T
    np.testing.assert_allclose((abs(amp) ** 2).sum(axis=2), 1, atol=1e-10)
    # This is the final crossing, on fresh copies with the indicated actual
    # bridge word. The two other readings are common across the five words.
    before = E[[bridge, leaf, access]].copy()
    move(1)
    after = E[[bridge, leaf, access]]
    bridge_cost = (
        (after[0, :, None] + 3 * n) ** 2 - (before[0, :, None] + 3 * n) ** 2
    ) / 18
    other = (after[1:] ** 2 - before[1:] ** 2) / 18
    bridge_price = (abs(amp) ** 2 * bridge_cost).sum(axis=2)
    entire = bridge_price + other.sum(axis=0)
    rows = []
    for i, (band, u, (x, y)) in enumerate(tasks):
        rows.append(
            [
                band,
                u,
                x,
                y,
                *ticks([before[2, i], other[1, i], *bridge_price[:, i], *entire[:, i]]),
            ]
        )
    return dict(
        manifest=a.sphere.MANIFEST,
        chart_sha256=CHART,
        plan=native.sha(HERE / "INCIDENT_PLAN.md"),
        first=native.sha(HERE / "records.json"),
        route=route,
        component=[g.V, g.S, g.F],
        meter_unit=N,
        settings=readings,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = ArgumentParser()
    p.add_argument("--archive-only", action="store_true")
    p.add_argument("--write", action="store_true")
    opt = p.parse_args()
    out = acquire(not opt.archive_only)
    fn = HERE / "incident.json"
    if opt.write:
        with fn.open("x") as f:
            json.dump(out, f, separators=(",", ":"))
            f.write("\n")
    saved = json.loads(fn.read_bytes())
    for m, b in zip(out["settings"], saved["settings"], strict=True):
        np.testing.assert_allclose(m.pop("meters"), b.pop("meters"), atol=100, rtol=0)
    for row, z in zip(out.pop("rows"), saved.pop("rows"), strict=True):
        assert row[:4] == z[:4]
        np.testing.assert_allclose(row[4:], z[4:], atol=100, rtol=0)
    assert out == saved
    print(
        "Verified three incident modes and 175 terminal bridge and complete-path rows."
    )
